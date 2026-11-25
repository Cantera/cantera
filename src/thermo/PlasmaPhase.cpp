//! @file PlasmaPhase.cpp

// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#include "cantera/thermo/PlasmaPhase.h"
#include "cantera/thermo/EEDFTwoTermApproximation.h"
#include <boost/math/special_functions/gamma.hpp>
#include "cantera/thermo/Species.h"
#include "cantera/base/global.h"
#include "cantera/numerics/eigen_dense.h"
#include "cantera/numerics/funcs.h"
#include "cantera/kinetics/Kinetics.h"
#include "cantera/kinetics/Reaction.h"
#include <boost/polymorphic_pointer_cast.hpp>
#include "cantera/kinetics/ElectronCollisionPlasmaRate.h"

namespace Cantera {

namespace {
    const double gamma = sqrt(2 * ElectronCharge / ElectronMass);
}

PlasmaPhase::PlasmaPhase(const string& inputFile, const string& id_)
{
    // Initialize the Boltzmann solver and default energy grid before reading
    // input so that isotropic/discretized EEDF setters have a valid grid.
    m_eedfSolver = make_unique<EEDFTwoTermApproximation>(this);

    double kTe_max = 60;
    size_t nGridCells = 301;
    m_nPoints = nGridCells + 1;
    m_eedfSolver->setLinearGrid(kTe_max, nGridCells);
    m_electronEnergyLevels = asVectorXd(m_eedfSolver->getGridEdge());
    m_electronEnergyDist.setZero(m_nPoints);

    // initial electron temperature; may be updated by input file data
    m_electronTemp = temperature();

    initThermoFile(inputFile, id_);
}

PlasmaPhase::~PlasmaPhase()
{
    if (shared_ptr<Solution> soln = m_soln.lock()) {
        soln->removeChangedCallback(this);
        soln->kinetics()->removeReactionAddedCallback(this);
    }
    for (size_t k = 0; k < nCollisions(); k++) {
        // remove callback
        m_collisions[k]->removeSetRateCallback(this);
    }
}

void PlasmaPhase::initThermo()
{
    IdealGasPhase::initThermo();

    // Check if there is an electron species in the phase.
    if (m_electronSpeciesIndex == npos) {
        throw CanteraError("PlasmaPhase::initThermo",
                           "No electron species found.");
    }
    updateVibrationalReservoirSpecies();
}

void PlasmaPhase::updateThermo() const
{
    // Update the heavy species thermodynamic properties
    // before updating the electron species properties.
    IdealGasPhase::updateThermo();
    static const int cacheId = m_cache.getId();
    CachedScalar cached = m_cache.getScalar(cacheId);
    double tempNow = temperature();
    double electronTempNow = electronTemperature();
    size_t k = m_electronSpeciesIndex;
    // If the electron temperature has changed since the last time these
    // properties were computed, recompute them.
    if (cached.state1 != tempNow || cached.state2 != electronTempNow) {
        // Evaluate the electron species thermodynamic properties
        // at the electron temperature.
        m_spthermo.update_single(k, electronTemperature(),
                m_cp0_R[k], m_h0_RT[k], m_s0_R[k]);
        cached.state1 = tempNow;
        cached.state2 = electronTempNow;

        // Update the electron Gibbs functions, with the electron temperature.
        m_g0_RT[k] = m_h0_RT[k] - m_s0_R[k];
    }
}

// ================================================================= //
//           Overridden from IdealGasPhase or ThermoPhase            //
// ================================================================= //

bool PlasmaPhase::addSpecies(shared_ptr<Species> spec)
{
    bool added = IdealGasPhase::addSpecies(spec);
    size_t k = m_kk - 1;

    if ((spec->name == "e" || spec->name == "Electron") ||
        (spec->composition.find("E") != spec->composition.end() &&
         spec->composition.size() == 1 &&
         spec->composition["E"] == 1)) {
        if (m_electronSpeciesIndex == npos) {
            m_electronSpeciesIndex = k;
        } else {
            throw CanteraError("PlasmaPhase::addSpecies",
                               "Cannot add species, {}. "
                               "Only one electron species is allowed.", spec->name);
        }
    }

    // Modifying the species in the phase may also means that the vibrational
    // reservoir species have been modified.
    // Set the flag to true to run a check.
    if (added) {
        m_vibrationalReservoirSpeciesNeedUpdate = true;
    }

    return added;
}

void PlasmaPhase::setSolution(std::weak_ptr<Solution> soln) {
    ThermoPhase::setSolution(soln);
    // Register callback function to be executed
    // when the thermo or kinetics object changed.
    if (shared_ptr<Solution> soln = m_soln.lock()) {
        soln->registerChangedCallback(this, [&]() {
            setCollisions();
        });
    }
}

void PlasmaPhase::getParameters(AnyMap& phaseNode) const
{
    IdealGasPhase::getParameters(phaseNode);

    // Preserve the phase-wide extrapolation policy in YAML.
    // The default "none" does not need to be written explicitly.
    if (m_crossSectionExtrapolationMode != "none") {
        phaseNode["cross-sections-extrapolation"] =
            m_crossSectionExtrapolationMode;
    }

    if (!m_vibrationalReservoirSpeciesMapping.empty()) {
        phaseNode["vibrational-reservoir-species-mapping"] =
            m_vibrationalReservoirSpeciesMapping;
    }
    AnyMap eedf;
    eedf["type"] = m_distributionType;
    vector<double> levels(m_nPoints);
    Eigen::Map<Eigen::ArrayXd>(levels.data(), m_nPoints) = m_electronEnergyLevels;
    eedf["energy-levels"] = levels;
    if (m_distributionType == "isotropic") {
        eedf["shape-factor"] = m_isotropicShapeFactor;
        eedf["mean-electron-energy"].setQuantity(meanElectronEnergy(), "eV");
    } else if (m_distributionType == "discretized") {
        vector<double> dist(m_nPoints);
        Eigen::Map<Eigen::ArrayXd>(dist.data(), m_nPoints) = m_electronEnergyDist;
        eedf["distribution"] = dist;
        eedf["normalize"] = m_do_normalizeElectronEnergyDist;
    }
    phaseNode["electron-energy-distribution"] = std::move(eedf);
}

void PlasmaPhase::setElectronEnergyDistributionParameters(const AnyMap& eedf)
{
    const string routineName = "PlasmaPhase::setElectronEnergyDistributionParameters";
    if (!eedf.hasKey("type")) {
        throw InputFileError(routineName, eedf,
            "The electron energy distribution mapping requires the key 'type'.");
    }

    m_distributionType = eedf["type"].asString();
    if (m_distributionType == "isotropic") {
        if (eedf.hasKey("shape-factor")) {
            setIsotropicShapeFactor(eedf["shape-factor"].asDouble());
        } else {
            throw InputFileError(routineName, eedf,
                "isotropic type requires shape-factor key.");
        }
        if (eedf.hasKey("mean-electron-energy")) {
            double energy = eedf.convert("mean-electron-energy", "eV");
            setMeanElectronEnergy(energy);
        } else {
            throw InputFileError(routineName, eedf,
                "isotropic type requires mean-electron-energy key.");
        }
        if (eedf.hasKey("energy-levels")) {
            auto levels = eedf["energy-levels"].asVector<double>();
            setElectronEnergyLevels(levels);
        }
        setIsotropicElectronEnergyDistribution();
    } else if (m_distributionType == "discretized") {
        if (!eedf.hasKey("energy-levels")) {
            throw InputFileError(routineName, eedf,
                "Cannot find key energy-levels.");
        }
        if (!eedf.hasKey("distribution")) {
            throw InputFileError(routineName, eedf,
                "Cannot find key distribution.");
        }
        if (eedf.hasKey("normalize")) {
            enableNormalizeElectronEnergyDist(eedf["normalize"].asBool());
        }
        auto levels = eedf["energy-levels"].asVector<double>();
        auto distribution = eedf["distribution"].asVector<double>(levels.size());
        setDiscretizedElectronEnergyDist(levels, distribution);
    } else if (m_distributionType == "Boltzmann-two-term") {
        if (eedf.hasKey("energy-levels")) {
            auto levels = eedf["energy-levels"].asVector<double>();
            m_eedfSolver->setCustomGrid(levels);
            m_eedfSolver->enableGridAdaptation(false);
            m_nPoints = levels.size();
        } else {
            if (!eedf.hasKey("initial-max-energy-level")) {
                throw InputFileError(routineName, eedf,
                    "Boltzmann-two-term requires either "
                    "'energy-levels' or 'initial-max-energy-level'.");
            }

            if (!eedf.hasKey("grid-cell-count")) {
                throw InputFileError(routineName, eedf,
                    "Boltzmann-two-term requires either 'energy-levels' "
                    "or 'grid-cell-count'.");
            }

            double initialMaxEnergy = eedf["initial-max-energy-level"].asDouble();
            size_t nGridCells = static_cast<size_t>(eedf["grid-cell-count"].asInt());

            if (!std::isfinite(initialMaxEnergy) || initialMaxEnergy <= 0.0) {
                throw InputFileError(routineName, eedf,
                    "initial-max-energy-level must be finite and greater than zero.");
            }

            if (nGridCells == 0) {
                throw InputFileError(routineName, eedf,
                    "grid-cell-count must be greater than zero.");
            }

            string energyLevelsDistribution =
                eedf.getString("energy-level-spacing", "linear");

            m_eedfSolver->setInitialGridParameters(
                initialMaxEnergy, nGridCells, energyLevelsDistribution);

            if (energyLevelsDistribution == "linear") {
                m_eedfSolver->setLinearGrid(initialMaxEnergy, nGridCells);
            } else if (energyLevelsDistribution == "quadratic") {
                m_eedfSolver->setQuadraticGrid(initialMaxEnergy, nGridCells);
            } else if (energyLevelsDistribution == "geometric") {
                if (eedf.hasKey("geometric-grid-ratio")) {
                    double ratio = eedf["geometric-grid-ratio"].asDouble();
                    if (!std::isfinite(ratio) || ratio <= 1.0) {
                        throw InputFileError(routineName, eedf,
                            "geometric-grid-ratio must be finite and greater than 1.0.");
                    }
                    m_eedfSolver->setGeometricGrid(initialMaxEnergy, nGridCells, ratio);
                } else {
                    m_eedfSolver->setGeometricGrid(initialMaxEnergy, nGridCells);
                }
            } else {
                throw InputFileError(routineName, eedf,
                    "energy-level-spacing should be linear, quadratic or geometric.");
            }

            if (eedf.hasKey("energy-grid-adaptation")) {
                const AnyMap adapt = eedf["energy-grid-adaptation"].as<AnyMap>();
                bool enabled = adapt.getBool("enabled", true);
                bool maxwellianReset = adapt.getBool("Maxwellian-reset", true);
                double minDecayDecades = adapt.getDouble("min-decay-decades", 10.0);
                double maxDecayDecades = adapt.getDouble("max-decay-decades", 12.0);
                double updateFactor = adapt.getDouble("update-factor", 0.1);
                size_t maxIterations = adapt.getInt("max-iterations", 1000);
                m_eedfSolver->enableGridAdaptation(enabled);
                m_eedfSolver->setGridAdaptationParameters(
                    minDecayDecades, maxDecayDecades, updateFactor, maxIterations,
                    maxwellianReset);
            } else {
                m_eedfSolver->enableGridAdaptation(false);
            }

            m_nPoints = nGridCells + 1;
        }

        if (eedf.hasKey("reduced-field-threshold-before-Maxwellian")) {
            double maxwellianThreshold =
                eedf.convert("reduced-field-threshold-before-Maxwellian", "Td");
            if (!std::isfinite(maxwellianThreshold) || maxwellianThreshold < 0.0) {
                throw InputFileError(routineName, eedf,
                    "reduced-field-threshold-before-Maxwellian must be finite "
                    "and non-negative.");
            }
            // The input to this function is expected to be in Townsend.
            m_eedfSolver->setReducedElectricFieldThresholdForMaxwellian(
                maxwellianThreshold);
        }

        auto levels = m_eedfSolver->getGridEdge();
        m_nPoints = levels.size();
        m_electronEnergyLevels = asVectorXd(levels);
        m_electronEnergyDist.setZero(static_cast<Eigen::Index>(m_nPoints));

        checkElectronEnergyLevels();
        electronEnergyLevelChanged();
    } else {
        throw InputFileError(routineName, eedf,
            "Unknown electron energy distribution type '{}'. Supported types are "
            "'isotropic', 'discretized', and 'Boltzmann-two-term'.",
            m_distributionType);
    }
}

void PlasmaPhase::setParameters(const AnyMap& phaseNode, const AnyMap& rootNode)
{
    IdealGasPhase::setParameters(phaseNode, rootNode);

    // Read the phase-wide cross-section extrapolation policy.
    m_crossSectionExtrapolationMode = phaseNode.getString("cross-sections-extrapolation", "none");

    if (m_crossSectionExtrapolationMode != "all" &&
        m_crossSectionExtrapolationMode != "none" &&
        m_crossSectionExtrapolationMode != "selected") {
        throw InputFileError("PlasmaPhase::setParameters", phaseNode,
            "Invalid 'cross-sections-extrapolation' value '{}'. Expected 'all', 'none', or 'selected'.",
            m_crossSectionExtrapolationMode);
    }

    if (phaseNode.hasKey("electron-energy-distribution")) {
        const AnyMap eedf = phaseNode["electron-energy-distribution"].as<AnyMap>();
        setElectronEnergyDistributionParameters(eedf);
    }

    m_vibrationalReservoirSpeciesMapping.clear();
    if (phaseNode.hasKey("vibrational-reservoir-species-mapping")) {
        m_vibrationalReservoirSpeciesMapping =
            phaseNode["vibrational-reservoir-species-mapping"].asMap<string>();
    }

    m_inputCollisionHasEquation.clear();

    if (rootNode.hasKey("electron-collisions")) {

        // Register every collision before the Kinetics object exists.
        for (const auto& item :
            rootNode["electron-collisions"].asVector<AnyMap>()) {

            auto rate = make_shared<ElectronCollisionPlasmaRate>(item);

            shared_ptr<Reaction> collision;
            const bool hasEquation = item.hasKey("equation");

            if (hasEquation) {

                // Reactive entry: construct an internal reaction. Species validation is deferred to Kinetics.
                collision = make_shared<Reaction>(item["equation"].asString(), rate);
                rate->setReactionContext(*collision, electronSpeciesName());

                // This synthetic object is not added to Kinetics.
                collision->setValid(false);

            } else {

                // Collision-only entry: target and kind are mandatory.
                if (!item.hasKey("target") || !item.hasKey("kind")) {
                    throw InputFileError(
                        "PlasmaPhase::setParameters", item,
                        "An electron collision without an equation requires both 'target' and 'kind'.");
                }

                Composition reactants, products;

                reactants[rate->target()] = 1.0;
                reactants[electronSpeciesName()] = 1.0;

                // The product may be an excited-state label that is not declared as a phase species.
                products[rate->product().empty() ? rate->target() : rate->product()] = 1.0;

                if (rate->kind() != "attachment") {
                    products[electronSpeciesName()] = (rate->kind() == "ionization") ? 2.0 : 1.0;
                }

                collision = make_shared<Reaction>(reactants, products, rate);
                collision->setValid(false);
            }

            addCollision(collision);
            m_inputCollisionHasEquation.push_back(hasEquation);
        }
    }
}

// ================================================================= //
//               Electron Energy Distribution Functions              //
// ================================================================= //

void PlasmaPhase::updateElectronEnergyDistribution()
{
    if (m_distributionType == "discretized") {
        throw CanteraError("PlasmaPhase::updateElectronEnergyDistribution",
            "Invalid for discretized electron energy distribution.");
    } else if (m_distributionType == "isotropic") {
        setIsotropicElectronEnergyDistribution();
    } else if (m_distributionType == "Boltzmann-two-term") {
        auto ierr = m_eedfSolver->calculateDistributionFunction();
        if (ierr == 0) {
            m_electronEnergyLevels = asVectorXd(m_eedfSolver->getGridEdge());
            m_electronEnergyDist = asVectorXd(m_eedfSolver->getEEDFEdge());
            m_nPoints = m_electronEnergyLevels.size();
            electronEnergyLevelChanged();

            // Keep the electron temperature consistent with the EEDF returned by
            // the Boltzmann solver.
            updateElectronTemperatureFromEnergyDist();
        } else {
            throw CanteraError("PlasmaPhase::updateElectronEnergyDistribution",
                "Call to calculateDistributionFunction failed.");
        }
    } else {
        throw CanteraError("PlasmaPhase::updateElectronEnergyDistribution",
            "Unknown method '{}' for determining EEDF", m_distributionType);
    }
    updateElectronEnergyDistDifference();
    electronEnergyDistributionChanged();
}

void PlasmaPhase::normalizeElectronEnergyDistribution() {
    Eigen::ArrayXd eps32 = m_electronEnergyLevels.pow(3./2.);
    double norm = 2./3. * numericalQuadrature(m_quadratureMethod,
                                              m_electronEnergyDist, eps32);
    if (norm < 0.0) {
        throw CanteraError("PlasmaPhase::normalizeElectronEnergyDistribution",
                           "The norm is negative. This might be caused by bad "
                           "electron energy distribution");
    }
    m_electronEnergyDist /= norm;
}

void PlasmaPhase::setElectronEnergyDistributionType(const string& type)
{
    if (type == "discretized" ||
        type == "isotropic" ||
        type == "Boltzmann-two-term") {
        m_distributionType = type;
    } else {
        throw CanteraError("PlasmaPhase::setElectronEnergyDistributionType",
            "Unknown type for electron energy distribution.");
    }
}

void PlasmaPhase::setIsotropicElectronEnergyDistribution()
{
    m_electronEnergyDist.resize(m_nPoints);
    double x = m_isotropicShapeFactor;
    double gamma1 = boost::math::tgamma(3.0 / 2.0 / x);
    double gamma2 = boost::math::tgamma(5.0 / 2.0 / x);
    double c1 = x * std::pow(gamma2, 1.5) / std::pow(gamma1, 2.5);
    double c2 = std::pow(gamma2 / gamma1, x);
    m_electronEnergyDist =
        c1  / std::pow(meanElectronEnergy(), 1.5) *
        (-c2 * (m_electronEnergyLevels /
        meanElectronEnergy()).pow(x)).exp();
    checkElectronEnergyDistribution();
}

void PlasmaPhase::setElectronTemperature(const double Te) {
    if (Te < 0.0) {
        throw CanteraError("PlasmaPhase::setElectronTemperature",
            "Electron temperature cannot be negative.");
    }
    m_electronTemp = Te;
    updateElectronEnergyDistribution();
}

void PlasmaPhase::beginEquilibrate()
{
    ThermoPhase::beginEquilibrate();

    if (!m_inEquilibrate) {
        m_inEquilibrate = true;
        // Remember current Te and lock Te -> T for the duration
        m_electronTempEquil = electronTemperature();
        setElectronTemperature(temperature());
    }
}

void PlasmaPhase::endEquilibrate()
{
    if (m_inEquilibrate) {
        // Restore Te to the pre-equilibrate value
        setElectronTemperature(m_electronTempEquil);
        m_inEquilibrate = false;
    }

    ThermoPhase::endEquilibrate();
}

void PlasmaPhase::setMeanElectronEnergy(double energy) {
    setElectronTemperature(2.0 / 3.0 * energy * ElectronCharge / Boltzmann);
}

void PlasmaPhase::setElectronEnergyLevels(span<const double> levels)
{
    m_nPoints = levels.size();
    m_electronEnergyLevels = Eigen::Map<const Eigen::ArrayXd>(levels.data(), m_nPoints);
    checkElectronEnergyLevels();
    electronEnergyLevelChanged();
    updateElectronEnergyDistribution();
}

void PlasmaPhase::electronEnergyDistributionChanged()
{
    m_distNum++;
}

void PlasmaPhase::electronEnergyLevelChanged()
{
    m_levelNum++;
    // Cross sections are interpolated on the energy levels
    if (m_collisions.size() > 0) {
        for (shared_ptr<Reaction> collision : m_collisions) {
            const auto& rate = boost::polymorphic_pointer_downcast
                <ElectronCollisionPlasmaRate>(collision->rate());
            rate->updateInterpolatedCrossSection(asSpan(m_electronEnergyLevels));
        }
    }
}

void PlasmaPhase::checkElectronEnergyLevels() const
{
    Eigen::ArrayXd h = m_electronEnergyLevels.tail(m_nPoints - 1) -
                       m_electronEnergyLevels.head(m_nPoints - 1);
    if (m_electronEnergyLevels[0] < 0.0 || (h <= 0.0).any()) {
        throw CanteraError("PlasmaPhase::checkElectronEnergyLevels",
            "Values of electron energy levels need to be positive and "
            "monotonically increasing.");
    }
}

void PlasmaPhase::checkElectronEnergyDistribution() const
{
    Eigen::ArrayXd h = m_electronEnergyLevels.tail(m_nPoints - 1) -
                       m_electronEnergyLevels.head(m_nPoints - 1);
    if ((m_electronEnergyDist < 0.0).any()) {
        throw CanteraError("PlasmaPhase::checkElectronEnergyDistribution",
            "Values of electron energy distribution cannot be negative.");
    }
    if (m_electronEnergyDist[m_nPoints - 1] > 0.01) {
        warn_user("PlasmaPhase::checkElectronEnergyDistribution",
        "The value of the last element of electron energy distribution exceed 0.01. "
        "This indicates that the value of electron energy level is not high enough "
        "to contain the isotropic distribution at mean electron energy of "
        "{} eV", meanElectronEnergy());
    }
}

void PlasmaPhase::setDiscretizedElectronEnergyDist(span<const double> levels,
                                                  span<const double> dist)
{
    m_distributionType = "discretized";
    m_nPoints = levels.size();
    m_electronEnergyLevels = asVectorXd(levels);
    m_electronEnergyDist = asVectorXd(dist);
    checkElectronEnergyLevels();
    if (m_do_normalizeElectronEnergyDist) {
        normalizeElectronEnergyDistribution();
    }
    checkElectronEnergyDistribution();
    updateElectronEnergyDistDifference();
    updateElectronTemperatureFromEnergyDist();
    electronEnergyLevelChanged();
    electronEnergyDistributionChanged();
}

void PlasmaPhase::updateElectronTemperatureFromEnergyDist()
{
    // calculate mean electron energy and electron temperature
    Eigen::ArrayXd eps52 = m_electronEnergyLevels.pow(5./2.);
    double epsilon_m = 2.0 / 5.0 * numericalQuadrature(m_quadratureMethod,
                                                       m_electronEnergyDist, eps52);
    if (epsilon_m < 0.0 && m_quadratureMethod == "simpson") {
        // try trapezoidal method
        epsilon_m = 2.0 / 5.0 * numericalQuadrature(
            "trapezoidal", m_electronEnergyDist, eps52);
    }

    if (epsilon_m < 0.0) {
        throw CanteraError("PlasmaPhase::updateElectronTemperatureFromEnergyDist",
            "The electron energy distribution produces negative electron temperature.");
    }

    m_electronTemp = 2.0 / 3.0 * epsilon_m * ElectronCharge / Boltzmann;
}

void PlasmaPhase::setIsotropicShapeFactor(double x) {
    m_isotropicShapeFactor = x;
    updateElectronEnergyDistribution();
}

void PlasmaPhase::setCollisions()
{
    if (shared_ptr<Solution> soln = m_soln.lock()) {
        shared_ptr<Kinetics> kin = soln->kinetics();
        if (!kin) {
            return;
        }

        // add collision from the initial list of reactions. Only add reactions we
        // haven't seen before
        set<Reaction*> existing;
        for (auto& R : m_collisions) {
            existing.insert(R.get());
        }
        for (size_t i = 0; i < kin->nReactions(); i++) {
            shared_ptr<Reaction> R = kin->reaction(i);
            if (R->rate()->type() != "electron-collision-plasma"
                || existing.count(R.get())) {
                continue;
            }
            addCollision(R);
        }

        // Register callback when reaction is added later.
        // Modifying collision reactions is not supported.
        kin->registerReactionAddedCallback(this, [this, kin]() {
            size_t i = kin->nReactions() - 1;
            if (kin->reaction(i)->type() == "electron-collision-plasma") {
                addCollision(kin->reaction(i));
            }
        });
    }
}


void PlasmaPhase::addCollision(shared_ptr<Reaction> collision)
{
    auto rate = std::dynamic_pointer_cast<ElectronCollisionPlasmaRate>(
        collision->rate());

    if (!rate) {
        throw CanteraError("PlasmaPhase::addCollision",
            "Reaction '{}' does not contain an ElectronCollisionPlasmaRate.",
            collision->equation());
    }

    if (!rate->hasCrossSectionData()) {
        throw CanteraError("PlasmaPhase::addCollision",
            "Electron collision '{}' has no tabulated cross-section data.",
            collision->equation());
    }

    // Apply the phase-wide policy to this collision.
    bool extrapolate = m_crossSectionExtrapolationMode == "all" ||
        (m_crossSectionExtrapolationMode == "selected" &&
        rate->extrapolateCrossSectionsRequested());

    rate->setCrossSectionExtrapolation(extrapolate);

    // Check whether this rate has already been registered.
    // Reactive entries in electron-collisions are first registered by
    // PlasmaPhase using a synthetic Reaction. Kinetics later constructs
    // its own Reaction, which shares the same rate object.
    for (size_t i = 0; i < m_collisionRates.size(); i++) {
        if (m_collisionRates[i] != rate) {
            continue;
        }

        // The exact same Reaction is already registered.
        // Nothing needs to be updated.
        if (m_collisions[i] == collision) {
            return;
        }

        // Replace the synthetic Reaction with the actual Kinetics Reaction without registering the collision a second time.
        m_collisions[i]->removeSetRateCallback(this);
        m_collisions[i] = collision;

        // Register the rate-change callback for internal collision objects.
        // Rate replacement is prohibited once an electron-collision reaction
        // has been registered with Kinetics.
        collision->registerSetRateCallback(this, [this, i]() {
            m_interp_cs_ready[i] = false;
            m_collisionRates[i] = std::dynamic_pointer_cast<ElectronCollisionPlasmaRate>(m_collisions[i]->rate());
        });

        // The existing cross-section data and solver registration
        // are preserved. No additional collision is created.
        return;
    }

    // Identify the target species from the reaction's reactants.
    // The electron species is excluded from the target search.
    string target;
    for (const auto& [name, coefficient] : collision->reactants) {
        if (name != electronSpeciesName()) {
            target = name;
            break;
        }
    }

    if (target.empty()) {
        throw CanteraError("PlasmaPhase::addCollision",
            "Error identifying target for collision with equation '{}'.",
            collision->equation());
    }

    // Determine the collision category before modifying the
    // internal state of PlasmaPhase.
    string kind = rate->kind();

    // Only one effective or elastic cross section is normally
    // allowed for a given target, unless explicitly marked
    // as a duplicate.
    if (kind == "effective" || kind == "elastic") {
        for (size_t k = 0; k < m_collisions.size(); k++) {
            if (m_collisions[k]->reactants == collision->reactants &&
                (m_collisionRates[k]->kind() == "elastic" ||
                 m_collisionRates[k]->kind() == "effective") &&
                !collision->duplicate) {
                throw CanteraError("PlasmaPhase::addCollision",
                    "Phase already contains an effective/elastic cross section for '{}'.", target);
            }
        }
    }

    // Resolve the target species index before modifying the collision vectors.
    size_t targetIndex = speciesIndex(target, true);

    // Index of the new collision in PlasmaPhase.
    size_t i = nCollisions();

    // Register the collision and its associated rate object.
    m_targetSpeciesIndices.emplace_back(targetIndex);
    m_collisions.emplace_back(collision);
    m_collisionRates.emplace_back(rate);
    m_interp_cs_ready.emplace_back(false);

    // Register a callback to update the cached rate pointer and invalidate
    // its interpolation cache if setRate() is called on this object.
    // Registered kinetic electron-collision reactions are locked.
    collision->registerSetRateCallback(this, [this, i]() {
        m_interp_cs_ready[i] = false;
        m_collisionRates[i] = std::dynamic_pointer_cast<ElectronCollisionPlasmaRate>(m_collisions[i]->rate());
    });

    // Resize the elastic energy-loss coefficient storage and
    // initialize the interpolated cross section for this collision.
    m_elasticElectronEnergyLossCoefficients.resize(nCollisions());
    updateInterpolatedCrossSection(i);

    // Register the collision with the appropriate category used
    // by the two-term Boltzmann solver.
    if (kind == "effective" || kind == "elastic") {
        m_kElastic.push_back(i);
    } else {
        m_kInelastic.push_back(i);
    }

    // Store the active cross-section table used by the EEDF solver,
    // including threshold normalization and optional extrapolation.
    auto levels = rate->energyLevels();
    m_energyLevels.emplace_back(levels.begin(), levels.end());

    auto sections = rate->crossSections();
    m_crossSections.emplace_back(sections.begin(), sections.end());

    // Invalidate the EEDF solver grid cache once, after all
    // collision data have been registered.
    m_eedfSolver->setGridCache();
}


bool PlasmaPhase::updateInterpolatedCrossSection(size_t i)
{
    if (m_interp_cs_ready[i]) {
        return false;
    }
    vector<double> levels(m_nPoints);
    Eigen::Map<Eigen::ArrayXd>(levels.data(), m_nPoints) = m_electronEnergyLevels;
    m_collisionRates[i]->updateInterpolatedCrossSection(levels);
    m_interp_cs_ready[i] = true;
    return true;
}

void PlasmaPhase::updateElectronEnergyDistDifference()
{
    m_electronEnergyDistDiff.resize(nElectronEnergyLevels());
    // Forward difference for the first point
    m_electronEnergyDistDiff[0] =
        (m_electronEnergyDist[1] - m_electronEnergyDist[0]) /
        (m_electronEnergyLevels[1] - m_electronEnergyLevels[0]);

    // Central difference for the middle points
    for (size_t i = 1; i < m_nPoints - 1; i++) {
        double h1 = m_electronEnergyLevels[i+1] - m_electronEnergyLevels[i];
        double h0 = m_electronEnergyLevels[i] - m_electronEnergyLevels[i-1];
        m_electronEnergyDistDiff[i] = (h0 * h0 * m_electronEnergyDist[i+1] +
                (h1 * h1 - h0 * h0) * m_electronEnergyDist[i] -
                h1 * h1 * m_electronEnergyDist[i-1]) /
                (h1 * h0) / (h1 + h0);
    }

    // Backward difference for the last point
    m_electronEnergyDistDiff[m_nPoints-1] =
        (m_electronEnergyDist[m_nPoints-1] -
        m_electronEnergyDist[m_nPoints-2]) /
        (m_electronEnergyLevels[m_nPoints-1] -
        m_electronEnergyLevels[m_nPoints-2]);
}

void PlasmaPhase::updateElasticElectronEnergyLossCoefficients()
{
    // cache of cross section plus distribution plus energy-level number
    static const int cacheId = m_cache.getId();
    CachedScalar last_stateNum = m_cache.getScalar(cacheId);

    // combine the distribution and energy level number
    int stateNum = m_distNum + m_levelNum;

    vector<bool> interpChanged(m_collisions.size());
    for (size_t i = 0; i < m_collisions.size(); i++) {
        interpChanged[i] = updateInterpolatedCrossSection(i);
    }

    if (last_stateNum.validate(temperature(), stateNum)) {
        // check each cross section, and only update coefficients that
        // the interpolated cross sections change
        for (size_t i = 0; i < m_collisions.size(); i++) {
            if (interpChanged[i]) {
                updateElasticElectronEnergyLossCoefficient(i);
            }
        }
    } else {
        // update every coefficient if distribution, temperature,
        // or energy levels change.
        for (size_t i = 0; i < m_collisions.size(); i++) {
            updateElasticElectronEnergyLossCoefficient(i);
        }
    }
}

void PlasmaPhase::updateElasticElectronEnergyLossCoefficient(size_t i)
{
    // @todo exclude attachment collisions
    size_t k = m_targetSpeciesIndices[i];

    // Map cross sections to Eigen::ArrayXd
    auto cs_array = Eigen::Map<const Eigen::ArrayXd>(
        m_collisionRates[i]->crossSectionInterpolated().data(),
        m_collisionRates[i]->crossSectionInterpolated().size()
    );

    // Mass ratio calculation
    double mass_ratio = ElectronMass / molecularWeight(k) * Avogadro;

    // Calculate the rate using Simpson's rule or trapezoidal rule
    Eigen::ArrayXd f0_plus = m_electronEnergyDist + Boltzmann * temperature() /
                                ElectronCharge * m_electronEnergyDistDiff;
    m_elasticElectronEnergyLossCoefficients[i] = 2.0 * mass_ratio * gamma *
        numericalQuadrature(
            m_quadratureMethod, 1.0 / 3.0 * f0_plus.cwiseProduct(cs_array),
            m_electronEnergyLevels.pow(3.0));
}

double PlasmaPhase::elasticPowerLoss()
{
    if (static_cast<size_t>(m_electronEnergyDist.size()) != m_nPoints
        || static_cast<size_t>(m_electronEnergyDistDiff.size()) != m_nPoints) {
        throw CanteraError("PlasmaPhase::elasticPowerLoss:",
            "EEDF not initialized");
    }

    updateElasticElectronEnergyLossCoefficients();
    // The elastic power loss includes the contributions from inelastic
    // collisions (inelastic recoil effects).

    vector<bool> hasEffectiveCrossSection(nSpecies(), false);

    for (size_t k : m_kElastic) {
        if (m_collisionRates[k]->kind() == "effective") {
            hasEffectiveCrossSection[m_targetSpeciesIndices[k]] = true;
        }
    }

    double rate = 0.0;
    for (size_t i = 0; i < nCollisions(); i++) {
        const size_t target = m_targetSpeciesIndices[i];
        const string& kind = m_collisionRates[i]->kind();

        // The effective cross section already contains all momentum-transfer
        // contributions for this target.
        if (hasEffectiveCrossSection[target] && kind != "effective") {
            continue;
        }

        rate += concentration(target) *
            m_elasticElectronEnergyLossCoefficients[i];
    }
    const double q_elastic = Avogadro * Avogadro * ElectronCharge *
                concentration(m_electronSpeciesIndex) * rate;

    if (!std::isfinite(q_elastic)) {
        throw CanteraError("PlasmaPhase::elasticPowerLoss:",
            "Non-finite elastic power loss");
    }

    return q_elastic;
}

double PlasmaPhase::electronMobility() const
{
    // Only implemented when using the Boltzmann two-term EEDF
    if (m_distributionType == "Boltzmann-two-term") {
        return m_eedfSolver->getElectronMobility();
    } else {
        throw NotImplementedError("PlasmaPhase::electronMobility",
            "Electron mobility is only available for 'Boltzmann-two-term' "
            "electron energy distributions.");
    }
}

// ================================================================= //
//           Molar Thermodynamic Properties of the Solution          //
// ================================================================= //

double PlasmaPhase::enthalpy_mole() const
{
    m_work.resize(m_kk);
    getPartialMolarEnthalpies(m_work);
    double h = 0.0;
    for (size_t k = 0; k < m_kk; ++k) {
        h += moleFraction(k) * m_work[k];
    }
    return h;
}

double PlasmaPhase::intEnergy_mole() const
{
    m_work.resize(m_kk);
    getPartialMolarIntEnergies(m_work);
    double u = 0.0;
    for (size_t k = 0; k < m_kk; ++k) {
        u += moleFraction(k) * m_work[k];
    }
    return u;
}

double PlasmaPhase::entropy_mole() const
{
    m_work.resize(m_kk);
    getPartialMolarEntropies(m_work);
    double s = 0.0;
    for (size_t k = 0; k < m_kk; ++k) {
        s += moleFraction(k) * m_work[k];
    }
    return s;
}

double PlasmaPhase::gibbs_mole() const
{
    m_work.resize(m_kk);
    getChemPotentials(m_work);
    double g = 0.0;
    for (size_t k = 0; k < m_kk; ++k) {
        g += moleFraction(k) * m_work[k];
    }
    return g;
}

// ================================================================= //
//                     Mechanical Equation of State                  //
// ================================================================= //

double PlasmaPhase::meanTemperature() const
{
    double T_g = temperature();
    double T_e = electronTemperature();
    double X_e = moleFraction(m_electronSpeciesIndex);
    return T_g + X_e * (T_e - T_g);
}

double PlasmaPhase::pressure() const {
    return GasConstant * meanTemperature() * density() / meanMolecularWeight();
}


// ================================================================= //
//                Chemical Potentials and Activities                 //
// ================================================================= //

double PlasmaPhase::standardConcentration(size_t k) const
{
    return pressure() / (GasConstant * temperature());
}

void PlasmaPhase::getActivities(span<double> a) const
{
    double tmp = temperature() / meanTemperature();
    for (size_t k = 0; k < nSpecies(); k++) {
        a[k] = tmp * moleFraction(k);
    }
}

void PlasmaPhase::getActivityCoefficients(span<double> ac) const
{
    checkArraySize("PlasmaPhase::getActivityCoefficients", ac.size(), m_kk);
    double tmp = temperature() / meanTemperature();
    for (size_t k = 0; k < m_kk; k++) {
        ac[k] = tmp;
    }
}


// ================================================================= //
//              Partial Molar Properties of the Solution             //
// ================================================================= //

void PlasmaPhase::getChemPotentials(span<double> mu) const
{
    IdealGasPhase::getChemPotentials(mu);
    size_t k = m_electronSpeciesIndex;
    double xx = std::max(SmallNumber, moleFraction(k));
    mu[k] += (RTe() - RT()) * log(xx);
}

void PlasmaPhase::getPartialMolarEnthalpies(span<double> hbar) const
{
    // Since the `updateThermo` is overriden in `PlasmaPhase`,
    // `enthalpy_RT_ref` returns \tilde{h}_k(T_k) / (R * T_k).
    // When calling `IdealGasPhase::getPartialMolarEnthalpies(hbar)`,
    // the `hbar` array is equal to \tilde{h}_k(T_k) * (R * T) / (R * T_k).
    // For all heavy species, T_k == T, so we get \tilde{h}_k(T).
    // For electrons, we need to multiply by T_e/T to get \tilde{h}_k(T_e).
    IdealGasPhase::getPartialMolarEnthalpies(hbar);
    hbar[m_electronSpeciesIndex] *= electronTemperature() / temperature();
}

void PlasmaPhase::getPartialMolarEntropies(span<double> sbar) const
{
    // Since the `updateThermo` is overriden in `PlasmaPhase`,
    // `entropy_R_ref` returns s^\text{ref}_k(T_k)/R.
    // When calling `IdealGasPhase::getPartialMolarEntropies(hbar)`,
    // the `sbar` array is equal to s^\text{ref}_k(T_k)*R/R - R ln(X_k P/P^ref).
    // Therefore, there is no need to correct for temperature.
    IdealGasPhase::getPartialMolarEntropies(sbar);
}

void PlasmaPhase::getPartialMolarIntEnergies(span<double> ubar) const
{
    checkArraySize("PlasmaPhase::getPartialMolarIntEnergies", ubar.size(), m_kk);
    auto _h = enthalpy_RT_ref();
    for (size_t k = 0; k < m_kk; k++) {
        ubar[k] = RT() * (_h[k] - 1.0);
    }
    // Redefine it for the electron species.
    size_t k = m_electronSpeciesIndex;
    ubar[k] = RTe() * (_h[k] - 1.0);
}

void PlasmaPhase::getPartialMolarVolumes(span<double> vbar) const
{
    double vol = RT() / pressure();
    for (size_t k = 0; k < m_kk; k++) {
        vbar[k] = vol;
    }
    vbar[m_electronSpeciesIndex] = RTe() / pressure();
}

// ================================================================= //
//  Properties of the Standard State of the Species in the Solution  //
// ================================================================= //

void PlasmaPhase::getStandardChemPotentials(span<double> muStar) const
{
    // After calling PlasmaPhase::getGibbs_ref, muStar = mu^\text{ref}_k(T_k)(T_k).
    // mu^\text{ref} is evaluated at T for heavy species and at Te for electrons.
    getGibbs_ref(muStar);

    // Then, we need to add R*T_k*ln(P/Pref) to mu^\text{ref}.
    // .. For heavy species, mu_star = mu^\text{ref}(T) + R*T*ln(P/Pref)
    double tmp = log(pressure() / refPressure()) * RT();
    for (size_t k = 0; k < m_kk; k++) {
        muStar[k] += tmp;
    }
    // .. For electrons, mu_star = mu^\text{ref}(Te) + R*T_e*ln(P/Pref)
    size_t k = m_electronSpeciesIndex;
    muStar[k] -= log(pressure() / refPressure()) * RT();
    muStar[k] += log(pressure() / refPressure()) * RTe();
}

void PlasmaPhase::getStandardVolumes(span<double> vol) const
{
    double tmp = RT() / pressure();
    for (size_t k = 0; k < m_kk; k++) {
        vol[k] = tmp;
    }
    vol[m_electronSpeciesIndex] = RTe() / pressure();
}

// ================================================================= //
//       Thermodynamic Values for the Species Reference States       //
// ================================================================= //

void PlasmaPhase::getGibbs_ref(span<double> g) const
{
    // Since the `updateThermo` is overriden in `PlasmaPhase`,
    // `gibbs_RT_ref` returns \mu^\text{ref}_k(T_k) / (R * T_k).
    // When calling `IdealGasPhase::getGibbs_ref(g)`,
    // the `g` array is equal to \mu^\text{ref}_k(T_k) * (R * T) / (R * T_k).
    // For all heavy species, T_k == T, so we get \mu^\text{ref}_k(T).
    // For electrons, we need to multiply by T_e/T to get \mu^\text{ref}_k(T_e).
    IdealGasPhase::getGibbs_ref(g);
    g[m_electronSpeciesIndex] *= electronTemperature() / temperature();
}

void PlasmaPhase::getStandardVolumes_ref(span<double> vol) const
{
    IdealGasPhase::getStandardVolumes_ref(vol);
    vol[m_electronSpeciesIndex] *= electronTemperature() / temperature();
}

// ================================================================= //
//                        Setting the State                          //
// ================================================================= //

void PlasmaPhase::setState(const AnyMap& input_state)
{
    AnyMap state = input_state;

    // Set electron temperature first.
    if (state.hasKey("electron-temperature")) {
        state["Te"] = state["electron-temperature"];
    }

    if (state.hasKey("Te")) {
        setElectronTemperature(state.convert("Te", "K"));
    }

    // Remap allowable synonyms for gas temperature after setting electron temperature,
    if (state.hasKey("gas-temperature")) {
        state["T"] = state["gas-temperature"];
    }
    if (state.hasKey("Tg")) {
        state["T"] = state["Tg"];
    }

    // Call the base class method to set the remaining state variables.
    IdealGasPhase::setState(state);
}

double PlasmaPhase::jouleHeatingPower() const
{
    // sigma = e * n_e * mu_e   [S/m];   q_J = sigma * E^2   [W/m^3]
    const double mu_e = electronMobility();    // m^2 / (V·s)
    if (mu_e <= 0.0) {
        return 0.0;
    }
    const double ne = concentration(m_electronSpeciesIndex) * Avogadro; // m^-3
    if (ne <= 0.0) {
        return 0.0;
    }
    const double E  = electricField(); // V/m
    if (E <= 0.0) {
        return 0.0;
    }
    const double sigma = ElectronCharge * ne * mu_e; // S/m
    return sigma * E * E; // W/m^3
}

double PlasmaPhase::intrinsicHeating()
{
    // Joule heating: sigma * E^2 [W/m^3]
    const double qJ = jouleHeatingPower();
    checkFinite(qJ);

    // set the check here to be updated at runtime
    checkVibrationalReservoirMoleFractions();

    return qJ;
}

void PlasmaPhase::updateVibrationalReservoirSpecies()
{
    m_vibrationalReservoirSpecies.clear();

    for (const auto& [reservoirName, baseName] : m_vibrationalReservoirSpeciesMapping) {
        size_t kReservoir = speciesIndex(reservoirName, false);
        size_t kBase = speciesIndex(baseName, false);

        if (kReservoir == npos) {
            throw CanteraError(
                "PlasmaPhase::updateVibrationalReservoirSpecies",
                "Vibrational reservoir species '{}' is not present "
                "in the phase.",
                reservoirName);
        }

        if (kBase == npos) {
            throw CanteraError(
                "PlasmaPhase::updateVibrationalReservoirSpecies",
                "Base species '{}' associated with vibrational "
                "reservoir '{}' is not present in the phase.",
                baseName,
                reservoirName);
        }

        VibrationalReservoirSpecies reservoir;
        reservoir.reservoirIndex = kReservoir;
        reservoir.baseSpeciesIndex = kBase;

        m_vibrationalReservoirSpecies.push_back(reservoir);
    }
    // the update being done, the flag can be set back to false.
    m_vibrationalReservoirSpeciesNeedUpdate = false;
}

void PlasmaPhase::checkVibrationalReservoirMoleFractions()
{
    if (m_vibrationalReservoirSpeciesNeedUpdate) {
        updateVibrationalReservoirSpecies();
    }

    const double resetThreshold = 0.5 * m_vibrationalMoleFractionThreshold;

    for (auto& reservoir : m_vibrationalReservoirSpecies) {
        const size_t kReservoir = reservoir.reservoirIndex;
        const size_t kBase = reservoir.baseSpeciesIndex;

        // Mole fractions of the vibrational reservoir species and of the base
        // species it is associated with
        const double Xv = moleFraction(kReservoir);
        const double Xb = moleFraction(kBase);

        const double pool = Xv + Xb;

        // Ignore species pools that are too diluted to meaningfully affect chemistry.
        if (pool <= m_vibrationalAbsoluteMoleFractionThreshold) {
            reservoir.warningActive = false;
            continue;
        }

        // Check that the fraction of vibrational species is not too high
        // with respect to its base species. Should this fraction be too high, there
        // is a risk for the phase chemistry to be altered by the reservoir:
        // the code raises a warning to the user.
        const double reservoirFraction = Xv / pool;

        // Re-arm the warning only after the reservoir fraction has
        // dropped sufficiently below the warning threshold.
        if (reservoir.warningActive) {
            if (reservoirFraction < resetThreshold) {
                reservoir.warningActive = false;
            }
            continue;
        }

        if (reservoirFraction > m_vibrationalMoleFractionThreshold) {
            const string& reservoirName = speciesName(kReservoir);
            const string& baseName = speciesName(kBase);

            warn_user("PlasmaPhase::checkVibrationalReservoirMoleFractions",
                      "Warning: fictive vibrational reservoir species '{}' contains "
                      "{:.3e} of the total '{}' pool. "
                      "X({}) = {:.3e}, X({}) = {:.3e}, threshold = {:.3e}. "
                      "Chemistry involving '{}' may be affected because part of the "
                      "material is stored in an inert vibrational reservoir.\n",
                      reservoirName,
                      reservoirFraction,
                      baseName,
                      reservoirName, Xv,
                      baseName, Xb,
                      m_vibrationalMoleFractionThreshold,
                      baseName);
            reservoir.warningActive = true;
        }
    }
}

}
