/**
 *  @file EEDFTwoTermApproximation.cpp
 *  EEDF Two-Term approximation solver.  Implementation file for class
 *  EEDFTwoTermApproximation.
 */

// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#include "cantera/thermo/EEDFTwoTermApproximation.h"
#include "cantera/base/ctexceptions.h"
#include "cantera/numerics/eigen_dense.h"
#include "cantera/numerics/funcs.h"
#include "cantera/thermo/PlasmaPhase.h"
#include "cantera/kinetics/ElectronCollisionPlasmaRate.h"
#include <numbers>
#include <limits>

namespace Cantera
{

typedef Eigen::SparseMatrix<double> SparseMat;

EEDFTwoTermApproximation::EEDFTwoTermApproximation(PlasmaPhase* s)
{
    // store a pointer to s.
    m_phase = s;
    m_first_call = true;
    m_has_EEDF = false;
    m_gamma = pow(2.0 * ElectronCharge / ElectronMass, 0.5);
}

void EEDFTwoTermApproximation::setGrowthModel(const string& growth)
{
    if (growth != "temporal" && growth != "spatial" && growth != "none") {
        throw CanteraError("EEDFTwoTermApproximation::setGrowthModel",
            "Unknown electron growth model '{}'. Expected 'temporal', "
            "'spatial', or 'none'.", growth);
    }

    if (m_growth == growth) {
        return;
    }

    m_growth = growth;
    m_has_EEDF = false;
    m_electronMobility = NAN;

    if (!m_gridEdge.empty()) {
        setGridCache();
    }
}

void EEDFTwoTermApproximation::setLinearGrid(double kTe_max, size_t ncell)
{
    m_points = ncell;
    m_gridCenter.resize(m_points);
    m_gridEdge.resize(m_points + 1);
    m_f0.resize(m_points);
    m_f0_edge.resize(m_points + 1);
    for (size_t j = 0; j < m_points; j++) {
        m_gridCenter[j] = kTe_max * ( j + 0.5 ) / m_points;
        m_gridEdge[j] = kTe_max * j / m_points;
    }
    m_gridEdge[m_points] = kTe_max;
    setGridCache();
}


void EEDFTwoTermApproximation::setQuadraticGrid(double kTe_max, size_t ncell)
{
    m_points = ncell;

    m_gridCenter.resize(m_points);
    m_gridEdge.resize(m_points + 1);
    m_f0.resize(m_points);
    m_f0_edge.resize(m_points + 1);

    double n = static_cast<double>(m_points);

    for (size_t j = 0; j <= m_points; j++) {
        double x = static_cast<double>(j);
        m_gridEdge[j] = kTe_max * x * (x + 1.0) / (n * (n + 1.0));
    }

    for (size_t j = 0; j < m_points; j++) {
        m_gridCenter[j] = 0.5 * (m_gridEdge[j] + m_gridEdge[j + 1]);
    }

    setGridCache();
}

void EEDFTwoTermApproximation::setGeometricGrid(double kTe_max, size_t ncell,
                                                double ratio)
{
    // First, a few checks to make sure the parameters are valid.
    if (ncell == 0) {
        throw CanteraError("EEDFTwoTermApproximation::setDirectGeometricGrid",
            "Number of cells must be positive.");
    }

    if (kTe_max <= 0.0) {
        throw CanteraError("EEDFTwoTermApproximation::setDirectGeometricGrid",
            "Maximum electron energy must be positive.");
    }

    if (ratio <= 0.0) {
        throw CanteraError("EEDFTwoTermApproximation::setDirectGeometricGrid",
            "Geometric ratio must be positive.");
    }

    if (std::abs(ratio - 1.0) < 1e-14) {
        setLinearGrid(kTe_max, ncell);
        return;
    }

    if (ratio < 1.0) {
        throw CanteraError("EEDFTwoTermApproximation::setDirectGeometricGrid",
            "For an increasing direct geometric grid, ratio must be larger than 1.");
    }

    m_points = ncell;
    m_gridCenter.resize(m_points);
    m_gridEdge.resize(m_points + 1);
    m_f0.resize(m_points);
    m_f0_edge.resize(m_points + 1);

    // The zero-energy boundary cannot belong to a positive geometric progression.
    // Therefore the first grid point is set to 0 and we impose a geometric progression
    // only from the second grid point only. This second grid point is computed to match
    // the requested number of cells, maximum grid energy and geometric ratio as
    // follows:
    //
    // E_1 = kTe_max / ratio^(N - 1)
    //
    // and then the progression is defined as follows:
    //
    // E_0 = 0
    // E_j = E_1 * ratio^(j - 1), j = 1, ..., N
    // E_N = kTe_max

    m_gridEdge[0] = 0.0;

    double firstEdge = kTe_max / std::pow(ratio, static_cast<double>(m_points - 1));

    m_gridEdge[1] = firstEdge;

    for (size_t j = 2; j <= m_points; j++) {
        m_gridEdge[j] = m_gridEdge[j - 1] * ratio;
    }

    // Avoid any rounding errors on the final boundary by imposing the requested value:
    m_gridEdge[m_points] = kTe_max;

    for (size_t j = 0; j < m_points; j++) {
        m_gridCenter[j] = 0.5 * (m_gridEdge[j] + m_gridEdge[j + 1]);
    }

    setGridCache();
    m_geometricRatio = ratio;
}

void EEDFTwoTermApproximation::setCustomGrid(span<const double> levels)
{
    checkArraySize("EEDFTwoTermApproximation::setCustomGrid", levels.size(), 2);

    m_points = levels.size() - 1;

    m_gridCenter.resize(m_points);
    m_gridEdge.resize(m_points + 1);
    m_f0.resize(m_points);
    m_f0_edge.resize(m_points + 1);

    for (size_t j = 0; j < m_points + 1; j++) {
        if (!std::isfinite(levels[j])) {
            throw CanteraError("EEDFTwoTermApproximation::setCustomGrid",
                "Energy grid contains a non-finite value.");
        }
        if (levels[j] < 0.0) {
            throw CanteraError("EEDFTwoTermApproximation::setCustomGrid",
                "Energy grid values must be non-negative.");
        }
        if (j > 0 && levels[j] <= levels[j - 1]) {
            throw CanteraError("EEDFTwoTermApproximation::setCustomGrid",
                "Energy grid values must be strictly increasing.");
        }

        m_gridEdge[j] = levels[j];
    }

    for (size_t j = 0; j < m_points; j++) {
        m_gridCenter[j] = 0.5 * (m_gridEdge[j] + m_gridEdge[j + 1]);
    }

    setGridCache();
}

int EEDFTwoTermApproximation::calculateDistributionFunction()
{
    if (m_first_call) {
        initSpeciesIndexCrossSections();
        m_negativeElasticCrossSectionWarningsIssued.assign(m_phase->nSpecies(), false);
        m_first_call = false;
    }

    updateMoleFractions();
    updateCrossSections();

    const double EN = m_phase->reducedElectricField();

    // Multiplicative factor converts from Td to SI units
    if (EN <= m_thresholdToMaxwellian*1e-21) {
        const double kTgas = Boltzmann * m_phase->temperature() / ElectronCharge;
        setMaxwellianDistribution(kTgas);
    } else {
        if (!m_has_EEDF) {
            setMaxwellianDistribution(m_init_kTe);
        }

        converge(m_f0);

        if (m_adaptGrid) {
            adaptEnergyGrid();
        }
    }

    // Project small negative EEDF components onto the positive part.
    // Limit the correction using the quadrature-based convergence metric.
    // For grids with non-negative quadrature weights, this criterion
    // bounds the weighted L1 perturbation by the solver tolerance.
    if (!m_f0.allFinite() || m_f0.maxCoeff() <= 0.0) {
        throw CanteraError(
            "EEDFTwoTermApproximation::calculateDistributionFunction",
            "Invalid EEDF.");
    }

    if (m_f0.minCoeff() < 0.0) {
        const Eigen::VectorXd negativePart = (-m_f0).cwiseMax(0.0);
        const double negativeMass = norm(negativePart, m_gridCenter);
        const double currentNorm = norm(m_f0, m_gridCenter);

        // For non-negative quadrature weights, the weighted L1 change
        // from positivity projection and renormalization is bounded by
        // 2 * negativeMass + abs(currentNorm - 1).
        const double correction = 2.0 * negativeMass
            + std::abs(currentNorm - 1.0);

        if (!std::isfinite(correction) || correction >= m_rtol) {
            throw CanteraError(
                "EEDFTwoTermApproximation::calculateDistributionFunction",
                "EEDF positivity correction exceeds convergence tolerance: "
                "negative mass = {}, normalization = {}, tolerance = {}.",
                negativeMass, currentNorm, m_rtol);
        }

        m_f0 = m_f0.cwiseMax(0.0);

        const double fNorm = norm(m_f0, m_gridCenter);
        if (!std::isfinite(fNorm) || fNorm <= 0.0) {
            throw CanteraError(
                "EEDFTwoTermApproximation::calculateDistributionFunction",
                "Invalid EEDF normalization after positivity projection.");
        }

        m_f0 /= fNorm;
    }

    // write the EEDF at grid edges
    vector<double> f(m_f0.data(), m_f0.data() + m_f0.rows() * m_f0.cols());
    vector<double> x(m_gridCenter.data(), m_gridCenter.data() + m_gridCenter.rows() * m_gridCenter.cols());
    for (size_t i = 0; i < m_points + 1; i++) {
        m_f0_edge[i] = linearInterp(m_gridEdge[i], x, f);
    }

    // update electron mobility
    m_electronMobility = electronMobility(m_f0);

    m_has_EEDF = true;

    // Warnings are diagnostic information for the initial calculation only. Keep them
    // disabled for every subsequent user-requested EEDF update.
    m_negativeElasticCrossSectionWarningsEnabled = false;

    return 0;
}

double EEDFTwoTermApproximation::linearInterpBounded(
    double x, span<const double> xpts, span<const double> fpts, double below_value,
    double above_value)
{
    AssertThrowMsg(!xpts.empty(), "linearInterpBounded", "x data empty");
    AssertThrowMsg(!fpts.empty(), "linearInterpBounded", "f(x) data empty");
    AssertThrowMsg(xpts.size() == fpts.size(), "linearInterpBounded",
        "len(xpts) = {}, len(fpts) = {}", xpts.size(), fpts.size());

    if (x < xpts.front()) {
        return below_value;
    }

    if (x > xpts.back()) {
        return above_value;
    }

    return linearInterp(x, xpts, fpts);
}

double EEDFTwoTermApproximation::interpolateCrossSection(
    double energy, span<const double> energyLevels,
    span<const double> crossSections)
{
    // Use constant extrapolation outside the tabulated range,
    // consistent with the default BOLSIG+ convention.
    return linearInterp(energy, energyLevels, crossSections);
}

void EEDFTwoTermApproximation::projectPreviousEEDFOnCurrentGrid(
    const Eigen::VectorXd& oldGridCenter, const Eigen::VectorXd& oldF0)
{
    if (oldGridCenter.size() != oldF0.size() || oldGridCenter.size() < 2) {
        throw CanteraError("EEDFTwoTermApproximation::projectPreviousEEDFOnCurrentGrid",
            "Previous EEDF and grid must have matching sizes of at least two points.");
    }

    const double fFloor = 1e-300;

    vector<double> oldGrid(oldGridCenter.data(),
        oldGridCenter.data() + oldGridCenter.size());

    vector<double> oldF(oldF0.data(),
        oldF0.data() + oldF0.size());

    for (size_t j = 0; j < m_points; j++) {
        m_f0(j) = std::max(fFloor,
            linearInterpBounded(m_gridCenter[j], oldGrid, oldF, fFloor, fFloor));
    }

    double fnorm = norm(m_f0, m_gridCenter);

    if (!std::isfinite(fnorm) || fnorm <= 0.0) {
        throw CanteraError("EEDFTwoTermApproximation::projectPreviousEEDFOnCurrentGrid",
            "Invalid norm after projecting previous EEDF onto the adapted grid.");
    }

    m_f0 /= fnorm;
}

void EEDFTwoTermApproximation::adaptEnergyGrid() {
    const double fFloor = 1e-300;

    for (size_t n = 0; n < m_maxGridAdaptIterations; n++) {
        double fLeft = std::max(std::abs(m_f0(0)), fFloor);
        double fRight = std::max(std::abs(m_f0(m_points - 1)), fFloor);
        double decades = std::log10(fLeft) - std::log10(fRight);

        if (!std::isfinite(decades)) {
            throw CanteraError("EEDFTwoTermApproximation::adaptEnergyGrid",
                "Non-finite EEDF decay detected during grid adaptation.");
        }

        if (decades < m_minEedfDecay) {
            // The right boundary is too low: the tail has not decayed enough.
            double newMaxEnergy = m_kTeMax * (1.0 + m_gridUpdateFactor);
            Eigen::VectorXd oldGridCenter = m_gridCenter;
            Eigen::VectorXd oldF0 = m_f0;
            updateGrid(newMaxEnergy);
            if (m_maxwellianReset) {
                setMaxwellianDistribution(m_init_kTe);
            } else {
                projectPreviousEEDFOnCurrentGrid(oldGridCenter, oldF0);
            }
            updateCrossSections();
            converge(m_f0);

        } else if (decades > m_maxEedfDecay) {
            // The right boundary is unnecessarily high.
            double newMaxEnergy = m_kTeMax / (1.0 + m_gridUpdateFactor);
            Eigen::VectorXd oldGridCenter = m_gridCenter;
            Eigen::VectorXd oldF0 = m_f0;
            updateGrid(newMaxEnergy);
            if (m_maxwellianReset) {
                setMaxwellianDistribution(m_init_kTe);
            } else {
                projectPreviousEEDFOnCurrentGrid(oldGridCenter, oldF0);
            }
            updateCrossSections();
            converge(m_f0);

        } else {
            break;
        }
    }
}

void EEDFTwoTermApproximation::setMaxwellianDistribution(double kTe)
{
    if (!std::isfinite(kTe) || kTe <= 0.0) {
        throw CanteraError("EEDFTwoTermApproximation::setMaxwellianDistribution",
            "Invalid electron temperature for Maxwellian EEDF: {}", kTe);
    }

    const double prefactor = 2.0 * std::numbers::inv_sqrtpi * std::pow(kTe, -1.5);

    for (size_t j = 0; j < m_points; j++) {
        m_f0(j) = prefactor * std::exp(-m_gridCenter[j] / kTe);
    }

    double fNorm = norm(m_f0, m_gridCenter);

    if (!std::isfinite(fNorm) || fNorm <= 0.0) {
        throw CanteraError("EEDFTwoTermApproximation::setMaxwellianDistribution",
            "Invalid normalization factor for Maxwellian EEDF.");
    }

    m_f0 /= fNorm;
}

void EEDFTwoTermApproximation::converge(Eigen::VectorXd& f0)
{
    double err0 = 0.0;
    double err1 = 0.0;
    double delta = m_delta0;

    if (m_maxn == 0) {
        throw CanteraError("EEDFTwoTermApproximation::converge",
                           "m_maxn is zero; no iterations will occur.");
    }
    if (m_points == 0) {
        throw CanteraError("EEDFTwoTermApproximation::converge",
                           "m_points is zero; the EEDF grid is empty.");
    }
    if (isnan(delta) || delta == 0.0) {
        throw CanteraError("EEDFTwoTermApproximation::converge",
                           "m_delta0 is NaN or zero; solver cannot update.");
    }

    for (size_t n = 0; n < m_maxn; n++) {
        if (0.0 < err1 && err1 < err0) {
            delta *= log(m_factorM) / (log(err0) - log(err1));
        }

        Eigen::VectorXd f0_old = f0;
        f0 = iterate(f0_old, delta);
        checkFinite("EEDFTwoTermApproximation::converge: f0", asSpan(f0));

        err0 = err1;
        Eigen::VectorXd Df0 = (f0_old - f0).cwiseAbs();
        err1 = norm(Df0, m_gridCenter);
        if (err1 < m_rtol) {
            break;
        } else if (n == m_maxn - 1) {
            throw CanteraError("WeaklyIonizedGas::converge", "Convergence failed");
        }
    }
}

Eigen::VectorXd EEDFTwoTermApproximation::iterate(const Eigen::VectorXd& f0, double delta)
{
    // CQM multiple call to vector_* and matrix_*
    // probably extremely ineficient
    // must be refactored!!

    SparseMat PQ(m_points, m_points);
    vector<double> g = vector_g(f0);

    for (size_t k : m_phase->kInelastic()) {
        if (m_growth == "none" &&
            m_phase->collisionRate(k)->kind() == "attachment") {
            continue;
        }

        SparseMat Q_k = matrix_Q(g, k);
        SparseMat P_k = matrix_P(g, k);
        PQ += (Q_k - P_k) * m_X_targets[m_klocTargets[k]];
    }

    SparseMat A = matrix_A(f0);
    SparseMat I(m_points, m_points);
    for (size_t i = 0; i < m_points; i++) {
        I.insert(i,i) = 1.0;
    }
    A -= PQ;
    A *= delta;
    A += I;

    // SparseLU :
    Eigen::SparseLU<SparseMat> solver(A);
    if (solver.info() == Eigen::NumericalIssue) {
        throw CanteraError("EEDFTwoTermApproximation::iterate",
            "Error SparseLU solver: NumericalIssue");
    } else if (solver.info() == Eigen::InvalidInput) {
        throw CanteraError("EEDFTwoTermApproximation::iterate",
            "Error SparseLU solver: InvalidInput");
    }
    if (solver.info() != Eigen::Success) {
        throw CanteraError("EEDFTwoTermApproximation::iterate",
            "SparseLU decomposition failed");
    }

    // solve f0
    Eigen::VectorXd f1 = solver.solve(f0);
    if(solver.info() != Eigen::Success) {
        throw CanteraError("EEDFTwoTermApproximation::iterate", "Solving failed");
    }

    checkFinite("EEDFTwoTermApproximation::converge: f0", asSpan(f1));
    f1 /= norm(f1, m_gridCenter);
    return f1;
}

double EEDFTwoTermApproximation::integralPQ(double a, double b, double u0, double u1,
                                            double g, double x0)
{
    double A1;
    double A2;
    if (g != 0.0) {
        double expm1a = expm1(g * (-a + x0));
        double expm1b = expm1(g * (-b + x0));
        double ag = a * g;
        double ag1 = ag + 1;
        double bg = b * g;
        double bg1 = bg + 1;
        A1 = (expm1a * ag1 + ag - expm1b * bg1 - bg) / (g*g);
        A2 = (expm1a * (2 * ag1 + ag * ag) + ag * (ag + 2) -
              expm1b * (2 * bg1 + bg * bg) - bg * (bg + 2)) / (g*g*g);
    } else {
        A1 = 0.5 * (b*b - a*a);
        A2 = 1.0 / 3.0 * (b*b*b - a*a*a);
    }

    // The interpolation formula of u(x) = c0 + c1 * x
    double c0 = (a * u1 - b * u0) / (a - b);
    double c1 = (u0 - u1) / (a - b);

    return c0 * A1 + c1 * A2;
}

vector<double> EEDFTwoTermApproximation::vector_g(const Eigen::VectorXd& f0)
{
    vector<double> g(m_points, 0.0);
    const double f_min = 1e-300;  // Smallest safe floating-point value

    // Handle first point (i = 0)
    double f1 = std::max(f0(1), f_min);
    double f0_ = std::max(f0(0), f_min);
    g[0] = log(f0_ / f1) / (m_gridCenter[1] - m_gridCenter[0]);

    // Handle last point (i = N)
    size_t N = m_points - 1;
    double fN = std::max(f0(N), f_min);
    double fNm1 = std::max(f0(N - 1), f_min);
    g[N] = log(fNm1 / fN) / (m_gridCenter[N] - m_gridCenter[N - 1]);

    // Handle interior points
    for (size_t i = 1; i < N; ++i) {
        double f_up   = std::max(f0(i + 1), f_min);
        double f_down = std::max(f0(i - 1), f_min);
        g[i] = log(f_down / f_up) / (m_gridCenter[i + 1] - m_gridCenter[i - 1]);
    }
    return g;
}

SparseMat EEDFTwoTermApproximation::matrix_P(span<const double> g, size_t k)
{
    SparseTriplets tripletList;
    for (size_t n = 0; n < m_eps[k].size(); n++) {
        double eps_a = m_eps[k][n][0];
        double eps_b = m_eps[k][n][1];
        double sigma_a = m_sigma[k][n][0];
        double sigma_b = m_sigma[k][n][1];
        auto j = static_cast<SparseMat::StorageIndex>(m_j[k][n]);
        double r = integralPQ(eps_a, eps_b, sigma_a, sigma_b, g[j], m_gridCenter[j]);
        double p = m_gamma * r;

        tripletList.emplace_back(j, j, p);
    }
    SparseMat P(m_points, m_points);
    P.setFromTriplets(tripletList.begin(), tripletList.end());
    return P;
}

SparseMat EEDFTwoTermApproximation::matrix_Q(span<const double> g, size_t k)
{
    SparseTriplets tripletList;
    for (size_t n = 0; n < m_eps[k].size(); n++) {
        double eps_a = m_eps[k][n][0];
        double eps_b = m_eps[k][n][1];
        double sigma_a = m_sigma[k][n][0];
        double sigma_b = m_sigma[k][n][1];
        auto i = static_cast<SparseMat::StorageIndex>(m_i[k][n]);
        auto j = static_cast<SparseMat::StorageIndex>(m_j[k][n]);
        double r = integralPQ(eps_a, eps_b, sigma_a, sigma_b, g[j], m_gridCenter[j]);
        double q = m_inFactor[k] * m_gamma * r;

        tripletList.emplace_back(i, j, q);
    }
    SparseMat Q(m_points, m_points);
    Q.setFromTriplets(tripletList.begin(), tripletList.end());
    return Q;
}

SparseMat EEDFTwoTermApproximation::matrix_A(const Eigen::VectorXd& f0)
{
    vector<double> a0(m_points + 1);
    vector<double> a1(m_points + 1);
    size_t N = m_points - 1;
    // Scharfetter-Gummel scheme
    double nu = netProductionFrequency(f0);
    a0[0] = NAN;
    a1[0] = NAN;
    a0[N+1] = NAN;
    a1[N+1] = NAN;

    double nDensity = m_phase->molarDensity() * Avogadro;
    double alpha = 0.0;
    double E = m_phase->electricField();

    if (!std::isfinite(nDensity) || nDensity <= 0.0 ||
        !std::isfinite(E) || !std::isfinite(nu)) {
        throw CanteraError("EEDFTwoTermApproximation::matrix_A",
            "Invalid number density, electric field, or net electron "
            "production frequency.");
    }

    if (m_growth == "spatial") {
        double mu = electronMobility(f0);
        double D = electronDiffusivity(f0);

        if (!std::isfinite(mu) || mu < 0.0 || !std::isfinite(D) || D <= 0.0 || E < 0.0) {
            throw CanteraError("EEDFTwoTermApproximation::matrix_A",
                "Spatial growth requires a finite non-negative mobility "
                "and electric field strength, and a finite positive diffusivity. "
                "mu = {}, D = {}, E = {}.", mu, D, E);
        }

        // Hagelaar and Pitchford (2005), Eq. (21).
        // nu and alpha denote the reduced quantities nu_i/N and alpha/N.
        const double drift = mu * E;
        const double driftSquared = drift * drift;
        const double source = 4.0 * D * nu * nDensity;
        double discriminant = driftSquared - source;

        if (!std::isfinite(discriminant)) {
            throw CanteraError("EEDFTwoTermApproximation::matrix_A",
                "Non-finite discriminant in the spatial growth model.");
        }

        // Allow only negative discriminants attributable to roundoff.
        const double tolerance = 64.0 * std::numeric_limits<double>::epsilon()
            * std::max(std::abs(driftSquared), std::abs(source));

        if (discriminant < -tolerance) {
            throw CanteraError("EEDFTwoTermApproximation::matrix_A",
                "Negative discriminant in the spatial growth model: {}. "
                "mu = {}, D = {}, E = {}, nu/N = {}, N = {}.",
                discriminant, mu, D, E, nu, nDensity);
        }

        discriminant = std::max(discriminant, 0.0);

        if (nu != 0.0) {
            alpha = (drift - sqrt(discriminant)) / 2.0 / D / nDensity;
        }

        if (!std::isfinite(alpha)) {
            throw CanteraError("EEDFTwoTermApproximation::matrix_A",
                "Non-finite reduced Townsend coefficient.");
        }
    }

    double sigma_tilde;
    double omega = 2 * Pi * m_phase->electricFieldFrequency();
    for (size_t j = 1; j < m_points; j++) {
        if (m_growth == "temporal") {
            sigma_tilde = m_totalCrossSectionEdge[j] + nu / pow(m_gridEdge[j], 0.5) / m_gamma;
        } else {
            sigma_tilde = m_totalCrossSectionEdge[j];
        }
        double q = omega / (nDensity * m_gamma * pow(m_gridEdge[j], 0.5));
        double W = -m_gamma * m_gridEdge[j] * m_gridEdge[j] * m_sigmaElastic[j];
        double F = sigma_tilde * sigma_tilde / (sigma_tilde * sigma_tilde + q * q);
        double DA = m_gamma / 3.0 * pow(E / nDensity, 2.0) * m_gridEdge[j];
        double DB = m_gamma * m_phase->temperature() * Boltzmann / ElectronCharge * m_gridEdge[j] * m_gridEdge[j] * m_sigmaElastic[j];
        double D = DA / sigma_tilde * F + DB;
        if (m_growth == "spatial" && alpha != 0.0) {
            W -= m_gamma / 3.0 * 2 * alpha * E / nDensity * m_gridEdge[j] / sigma_tilde;
        }

        const double deltaEnergy = m_gridCenter[j] - m_gridCenter[j-1];

        if (!std::isfinite(D) || D == 0.0) {
            throw CanteraError("EEDFTwoTermApproximation::matrix_A",
                "Zero or non-finite energy-space diffusion "
                "coefficient at {} eV: {}.",
                m_gridEdge[j], D);
        }

        double z = W * deltaEnergy / D;

        if (!std::isfinite(z)) {
            throw CanteraError("matrix_A", "Non-finite Peclet number encountered");
        }

        if (std::abs(z) > 500) {
            warn_user("EEDFTwoTermApproximation::matrix_A",
                "Large Peclet number z = {:.3e} at j = {}. "
                "W = {:.3e}, D = {:.3e}, E/N = {:.3e}\n",
                z, j, W, D, E / nDensity);
        }

        // Evaluate the Scharfetter-Gummel coefficients without cancellation
        // near zero or exponential overflow at large Peclet numbers.
        if (z == 0.0) {
            // Pure diffusion limit.
            a0[j] = D / deltaEnergy;
            a1[j] = -a0[j];
        } else if (z > 0.0) {
            a0[j] = -W / std::expm1(-z);
            a1[j] = -a0[j] * std::exp(-z);
        } else {
            a1[j] = -W / std::expm1(z);
            a0[j] = -a1[j] * std::exp(z);
        }

        if (!std::isfinite(a0[j]) || !std::isfinite(a1[j])) {
            throw CanteraError("EEDFTwoTermApproximation::matrix_A",
                "Non-finite Scharfetter-Gummel coefficients at {} eV.",
                m_gridEdge[j]);
        }
    }

    SparseTriplets tripletList;
    // center diagonal
    // zero flux b.c. at energy = 0
    tripletList.emplace_back(0, 0, a0[1]);

    for (size_t j = 1; j < m_points - 1; j++) {
        tripletList.emplace_back(j, j, a0[j+1] - a1[j]);
    }

    // upper diagonal
    for (size_t j = 0; j < m_points - 1; j++) {
        tripletList.emplace_back(j, j+1, a1[j+1]);
    }

    // lower diagonal
    for (size_t j = 1; j < m_points; j++) {
        tripletList.emplace_back(j, j-1, -a0[j]);
    }

    // zero flux b.c.
    tripletList.emplace_back(N, N, -a1[N]);

    SparseMat A(m_points, m_points);
    A.setFromTriplets(tripletList.begin(), tripletList.end());

    //plus G
    SparseMat G(m_points, m_points);
    if (m_growth == "temporal") {
        for (size_t i = 0; i < m_points; i++) {
            G.insert(i, i) = 2.0 / 3.0 * (pow(m_gridEdge[i+1], 1.5) - pow(m_gridEdge[i], 1.5)) * nu;
        }
    } else if (m_growth == "spatial" && alpha != 0.0) {
        double nDensity = m_phase->molarDensity() * Avogadro;
        for (size_t i = 0; i < m_points; i++) {
            double sigma_c = 0.5 * (m_totalCrossSectionEdge[i] + m_totalCrossSectionEdge[i + 1]);
            G.insert(i, i) = - alpha * m_gamma / 3 * (alpha * (pow(m_gridEdge[i + 1], 2) - pow(m_gridEdge[i], 2)) / sigma_c / 2
                 - E / nDensity * (m_gridEdge[i + 1] / m_totalCrossSectionEdge[i + 1] - m_gridEdge[i] / m_totalCrossSectionEdge[i]));
        }
    }
    return A + G;
}

double EEDFTwoTermApproximation::netProductionFrequency(const Eigen::VectorXd& f0)
{
    // In the no-growth model, the collision operator conserves
    // electron number: ionization is treated as excitation and
    // attachment is neglected.
    if (m_growth == "none") {
        return 0.0;
    }

    double nu = 0.0;
    vector<double> g = vector_g(f0);

    for (size_t k = 0; k < m_phase->nCollisions(); k++) {
        if (m_phase->collisionRate(k)->kind() == "ionization" ||
            m_phase->collisionRate(k)->kind() == "attachment") {
            SparseMat PQ = (matrix_Q(g, k) - matrix_P(g, k)) *
                              m_X_targets[m_klocTargets[k]];
            Eigen::VectorXd s = PQ * f0;
            checkFinite("EEDFTwoTermApproximation::netProductionFrequency: s",
                        asSpan(s));
            nu += s.sum();
        }
    }
    return nu;
}

double EEDFTwoTermApproximation::electronDiffusivity(const Eigen::VectorXd& f0)
{
    vector<double> y(m_points, 0.0);
    double nu = (m_growth == "temporal") ? netProductionFrequency(f0) : 0.0;

    for (size_t i = 0; i < m_points; i++) {
        if (m_gridCenter[i] != 0.0) {
            double sigma_tilde = m_totalCrossSectionCenter[i];

            if (m_growth == "temporal") {
                sigma_tilde += nu / m_gamma / pow(m_gridCenter[i], 0.5);
            }

            y[i] = m_gridCenter[i] * f0(i) / sigma_tilde;
        }
    }

    double nDensity = m_phase->molarDensity() * Avogadro;
    auto f = Eigen::Map<const Eigen::ArrayXd>(y.data(), y.size());
    auto x = Eigen::Map<const Eigen::ArrayXd>(
        m_gridCenter.data(), m_gridCenter.size());
    return 1./3. * m_gamma * simpson(f, x) / nDensity;
}

double EEDFTwoTermApproximation::electronMobility(const Eigen::VectorXd& f0)
{
    double nu = (m_growth == "temporal") ? netProductionFrequency(f0) : 0.0;
    vector<double> y(m_points + 1, 0.0);

    for (size_t i = 1; i < m_points; i++) {
        // calculate df0 at i-1/2
        double df0 = (f0(i) - f0(i-1)) / (m_gridCenter[i] - m_gridCenter[i-1]);

        if (m_gridEdge[i] != 0.0) {
            double sigma_tilde = m_totalCrossSectionEdge[i];

            if (m_growth == "temporal") {
                sigma_tilde += nu / m_gamma / pow(m_gridEdge[i], 0.5);
            }

            y[i] = m_gridEdge[i] * df0 / sigma_tilde;
        }
    }

    double nDensity = m_phase->molarDensity() * Avogadro;
    return -1./3. * m_gamma *
        simpson(asVectorXd(y), asVectorXd(m_gridEdge)) / nDensity;
}

void EEDFTwoTermApproximation::initSpeciesIndexCrossSections()
{
    // set up target index
    m_kTargets.resize(m_phase->nCollisions());
    m_klocTargets.resize(m_phase->nCollisions());
    for (size_t k = 0; k < m_phase->nCollisions(); k++) {
        m_kTargets[k] = m_phase->targetIndex(k);
        // Check if it is a new target or not :
        auto it = find(m_k_lg_Targets.begin(), m_k_lg_Targets.end(), m_kTargets[k]);

        if (it == m_k_lg_Targets.end()){
            m_k_lg_Targets.push_back(m_kTargets[k]);
            m_klocTargets[k] = m_k_lg_Targets.size() - 1;
        } else {
            m_klocTargets[k] = distance(m_k_lg_Targets.begin(), it);
        }
    }

    m_X_targets.resize(m_k_lg_Targets.size());
    m_X_targets_prev.resize(m_k_lg_Targets.size());
    for (size_t k = 0; k < m_X_targets.size(); k++) {
        size_t k_glob = m_k_lg_Targets[k];
        m_X_targets[k] = m_phase->moleFraction(k_glob);
        m_X_targets_prev[k] = m_phase->moleFraction(k_glob);
    }

    // set up indices of species which has no cross-section data
    for (size_t k = 0; k < m_phase->nSpecies(); k++) {
        auto it = std::find(m_kTargets.begin(), m_kTargets.end(), k);
        if (it == m_kTargets.end()) {
            m_kOthers.push_back(k);
        }
    }
}

void EEDFTwoTermApproximation::updateCrossSections()
{
    // Compute sigma_m and sigma_\epsilon
    calculateTotalCrossSection();
    calculateTotalElasticCrossSection();
}

// Update the species mole fractions used for EEDF computation
void EEDFTwoTermApproximation::updateMoleFractions()
{
    double tmp_sum = 0.0;
    for (size_t k = 0; k < m_X_targets.size(); k++) {
        m_X_targets[k] = m_phase->moleFraction(m_k_lg_Targets[k]);
        tmp_sum = tmp_sum + m_phase->moleFraction(m_k_lg_Targets[k]);
    }

    // Normalize the mole fractions to unity:
    for (size_t k = 0; k < m_X_targets.size(); k++) {
        m_X_targets[k] = m_X_targets[k] / tmp_sum;
    }
}

void EEDFTwoTermApproximation::calculateTotalCrossSection()
{
    m_totalCrossSectionCenter.assign(m_points, 0.0);
    m_totalCrossSectionEdge.assign(m_points + 1, 0.0);

    vector<bool> hasEffectiveCrossSection(m_phase->nSpecies(), false);

    for (size_t k : m_phase->kElastic()) {
        if (m_phase->collisionRate(k)->kind() == "effective") {
            hasEffectiveCrossSection[m_phase->targetIndex(k)] = true;
        }
    }

    for (size_t k = 0; k < m_phase->nCollisions(); k++) {
        const size_t target = m_phase->targetIndex(k);
        const string& kind = m_phase->collisionRate(k)->kind();

        const bool ignoreAttachment = m_growth == "none" && kind == "attachment";

        // An effective cross section already contains the elastic and
        // inelastic contributions for its target. Adding the individual
        // inelastic channels would count them twice.
        // When growth is neglected, subtract the attachment contribution
        // from effective cross sections instead of adding it.
        if (hasEffectiveCrossSection[target] && kind != "effective" && !ignoreAttachment) {
            continue;
        }

        if (ignoreAttachment && !hasEffectiveCrossSection[target]) {
            continue;
        }

        auto levels = m_phase->collisionRate(k)->energyLevels();
        auto sections = m_phase->collisionRate(k)->crossSections();
        const double moleFraction = m_X_targets[m_klocTargets[k]];
        const double weight = ignoreAttachment ? -moleFraction : moleFraction;

        for (size_t i = 0; i < m_points; i++) {
            m_totalCrossSectionCenter[i] += weight *
                interpolateCrossSection(m_gridCenter[i], levels, sections);
        }

        for (size_t i = 0; i < m_points + 1; i++) {
            m_totalCrossSectionEdge[i] += weight *
                interpolateCrossSection(m_gridEdge[i], levels, sections);
        }
    }
}

void EEDFTwoTermApproximation::calculateTotalElasticCrossSection()
{
    m_sigmaElastic.assign(m_points, 0.0);

    struct NegativeCrossSectionSample {
        size_t gridIndex;
        double value;
    };

    // Negative reconstructed values are collected first so that diagnostics can be
    // emitted once per target instead to avoid the spam once per energy-grid point.
    vector<vector<NegativeCrossSectionSample>> negativeSamples(m_phase->nSpecies());

    for (size_t k : m_phase->kElastic()) {
        auto rate = m_phase->collisionRate(k);
        auto levels = rate->energyLevels();
        auto sections = rate->crossSections();
        size_t target = m_phase->targetIndex(k);
        double massRatio = ElectronMass / (m_phase->molecularWeight(target) / Avogadro);
        double moleFraction = m_X_targets[m_klocTargets[k]];

        for (size_t i = 0; i < m_points; i++) {
            double energy = m_gridEdge[i];
            double elasticCrossSection = interpolateCrossSection(energy, levels, sections);
            if (rate->kind() == "effective") {
                // By definition:
                //
                // effective = elastic momentum transfer
                //           + sum(forward inelastic cross sections)
                //
                // Reconstruct the elastic contribution directly on the EEDF
                // grid to avoid interpolation through an intermediate grid.
                for (size_t kInelastic : m_phase->kInelastic()) {
                    if (m_phase->targetIndex(kInelastic) != target) {
                        continue;
                    }

                    auto inelasticRate = m_phase->collisionRate(kInelastic);
                    elasticCrossSection -= interpolateCrossSection(energy,
                        inelasticRate->energyLevels(), inelasticRate->crossSections());
                }

                if (elasticCrossSection < 0.0) {
                    negativeSamples[target].push_back({i, elasticCrossSection});
                }
            }
            m_sigmaElastic[i] += 2.0 * massRatio * moleFraction * elasticCrossSection;
        }
    }
    // the function already performed its main job, the following is to emit
    // readable diagnostics to the user instead of spamming the log
    // with one warning per negative grid point.
    for (size_t target = 0; target < negativeSamples.size(); target++) {
        auto& samples = negativeSamples[target];
        if (samples.empty() || !m_negativeElasticCrossSectionWarningsEnabled
            || m_negativeElasticCrossSectionWarningsIssued[target]) {
            continue;
        }

        // More than one effective data set for the same target is normally rejected
        // by PlasmaPhase. Sort and merge duplicate grid indices defensively, retaining
        // the most negative reconstructed value at each point.
        std::sort(samples.begin(), samples.end(),
            [](const auto& left, const auto& right) {
                return left.gridIndex < right.gridIndex;
            });

        vector<NegativeCrossSectionSample> uniqueSamples;
        uniqueSamples.reserve(samples.size());

        for (const auto& sample : samples) {
            if (!uniqueSamples.empty()
                && uniqueSamples.back().gridIndex == sample.gridIndex) {
                uniqueSamples.back().value = std::min(
                    uniqueSamples.back().value, sample.value);
            } else {
                uniqueSamples.push_back(sample);
            }
        }

        fmt::memory_buffer details;

        size_t first = 0;
        size_t regionCount = 0;

        while (first < uniqueSamples.size()) {
            size_t last = first;
            size_t minimum = first;

            // Consecutive negative grid points form one negative interval.
            while (last + 1 < uniqueSamples.size()
                && uniqueSamples[last + 1].gridIndex
                    == uniqueSamples[last].gridIndex + 1) {
                last++;

                if (uniqueSamples[last].value < uniqueSamples[minimum].value) {
                    minimum = last;
                }
            }

            if (regionCount > 0) {
                fmt_append(details, "; ");
            }

            const size_t firstIndex = uniqueSamples[first].gridIndex;
            const size_t lastIndex = uniqueSamples[last].gridIndex;
            const size_t minimumIndex = uniqueSamples[minimum].gridIndex;

            if (first == last) {
                // A single isolated negative grid point.
                fmt_append(details, "point {:.8g} eV (sigma_el = {:.8g} m^2)",
                    m_gridEdge[firstIndex], uniqueSamples[first].value);
            } else {
                // Two or more consecutive negative points.
                fmt_append(details,
                    "interval [{:.8g}, {:.8g}] eV "
                    "({} grid points; minimum sigma_el = {:.8g} m^2 at {:.8g} eV)",
                    m_gridEdge[firstIndex], m_gridEdge[lastIndex],
                    last - first + 1, uniqueSamples[minimum].value,
                    m_gridEdge[minimumIndex]);
            }

            regionCount++;
            first = last + 1;
        }

        warn_user("EEDFTwoTermApproximation::"
            "calculateTotalElasticCrossSection",
            "Reconstructed elastic cross section for target '{}' is negative at {}. "
            "The effective cross section is smaller than the sum of the inelastic "
            "cross sections over these energies; the input data are inconsistent "
            "with the LXCat definition of an effective cross section.",
            m_phase->speciesName(target), to_string(details));
        m_negativeElasticCrossSectionWarningsIssued[target] = true;
    }
}

void EEDFTwoTermApproximation::setGridCache()
{
    m_has_EEDF = false;
    m_electronMobility = NAN;
    m_inFactor.resize(m_phase->nCollisions());

    m_sigma.clear();
    m_sigma.resize(m_phase->nCollisions());
    m_eps.clear();
    m_eps.resize(m_phase->nCollisions());
    m_j.clear();
    m_j.resize(m_phase->nCollisions());
    m_i.clear();
    m_i.resize(m_phase->nCollisions());
    for (size_t k = 0; k < m_phase->nCollisions(); k++) {
        auto& collision = m_phase->collisionRate(k);
        const auto& kind = collision->kind();

        // When growth is neglected, ionization is treated as excitation
        // and attachment is omitted from the Boltzmann equation.
        if (kind == "attachment") {
            m_inFactor[k] = 0;
            if (m_growth == "none") {
                continue;
            }
        } else if (kind == "ionization" && m_growth != "none") {
            m_inFactor[k] = 2;
        } else {
            m_inFactor[k] = 1;
        }

        auto x = collision->energyLevels();
        auto y = collision->crossSections();
        vector<double> eps1(m_points + 1);
        int shiftFactor = (kind == "ionization" && m_growth != "none") ? 2 : 1;

        for (size_t i = 0; i < m_points + 1; i++) {
            eps1[i] = clip(shiftFactor * m_gridEdge[i] + collision->threshold(),
                           m_gridEdge[0] + 1e-9, m_gridEdge[m_points] - 1e-9);
        }
        vector<double> nodes = eps1;
        for (size_t i = 0; i < m_points + 1; i++) {
            if (m_gridEdge[i] >= eps1[0] && m_gridEdge[i] <= eps1[m_points]) {
                nodes.push_back(m_gridEdge[i]);
            }
        }
        for (size_t i = 0; i < x.size(); i++) {
            if (x[i] >= eps1[0] && x[i] <= eps1[m_points]) {
                nodes.push_back(x[i]);
            }
        }

        std::sort(nodes.begin(), nodes.end());
        auto last = std::unique(nodes.begin(), nodes.end());
        nodes.resize(std::distance(nodes.begin(), last));
        vector<double> sigma0(nodes.size());
        for (size_t i = 0; i < nodes.size(); i++) {
            sigma0[i] = interpolateCrossSection(nodes[i], x, y);
        }

        // search position of cell j
        for (size_t i = 1; i < nodes.size(); i++) {
            auto low = std::lower_bound(m_gridEdge.begin(), m_gridEdge.end(), nodes[i]);
            m_j[k].push_back(low - m_gridEdge.begin() - 1);
        }

        // search position of cell i
        for (size_t i = 1; i < nodes.size(); i++) {
            auto low = std::lower_bound(eps1.begin(), eps1.end(), nodes[i]);
            m_i[k].push_back(low - eps1.begin() - 1);
        }

        // construct sigma
        for (size_t i = 0; i < nodes.size() - 1; i++) {
            m_sigma[k].push_back({sigma0[i], sigma0[i+1]});
        }

        // construct eps
        for (size_t i = 0; i < nodes.size() - 1; i++) {
            m_eps[k].push_back({nodes[i], nodes[i+1]});
        }

        // construct sigma_offset
        vector<double> x_offset(collision->energyLevels().begin(),
                                collision->energyLevels().end());
        for (auto& element : x_offset) {
            element -= collision->threshold();
        }
    }
}

double EEDFTwoTermApproximation::norm(const Eigen::VectorXd& f, const Eigen::VectorXd& grid)
{
    string m_quadratureMethod = "simpson";
    Eigen::VectorXd p(f.size());
    for (int i = 0; i < f.size(); i++) {
        p[i] = f(i) * pow(grid[i], 0.5);
    }
    return numericalQuadrature(m_quadratureMethod, p, grid);
}

void EEDFTwoTermApproximation::setInitialGridParameters(
    double initialMaxEnergy, size_t nGridCells, const string& gridType)
{
    if (!std::isfinite(initialMaxEnergy) || initialMaxEnergy <= 0.0) {
        throw CanteraError("EEDFTwoTermApproximation::setInitialGridParameters",
            "initialMaxEnergy must be finite and greater than zero.");
    }

    if (nGridCells == 0) {
        throw CanteraError("EEDFTwoTermApproximation::setInitialGridParameters",
            "nGridCells must be greater than zero.");
    }

    if (gridType != "linear" &&
        gridType != "quadratic" &&
        gridType != "geometric") {
        throw CanteraError("EEDFTwoTermApproximation::setInitialGridParameters",
            "Unknown energy grid type '{}'. Expected linear, quadratic or geometric.",
            gridType);
    }

    m_kTeMax = initialMaxEnergy;
    m_initialGridCells = nGridCells;
    m_gridType = gridType;
}

void EEDFTwoTermApproximation::enableGridAdaptation(bool enabled)
{
    m_adaptGrid = enabled;
}

void EEDFTwoTermApproximation::setGridAdaptationParameters(
    double minDecayDecades, double maxDecayDecades, double updateFactor,
    size_t maxIterations, bool maxwellianReset)
{
    if (!std::isfinite(minDecayDecades) || !std::isfinite(maxDecayDecades) ||
        minDecayDecades <= 0.0 || maxDecayDecades <= minDecayDecades) {
        throw CanteraError("EEDFTwoTermApproximation::setGridAdaptationParameters",
            "Require 0 < min_decay_decades < max_decay_decades.");
    }

    if (!std::isfinite(updateFactor) || updateFactor <= 0.0) {
        throw CanteraError("EEDFTwoTermApproximation::setGridAdaptationParameters",
            "update_factor must be finite and greater than zero.");
    }

    if (maxIterations == 0) {
        throw CanteraError("EEDFTwoTermApproximation::setGridAdaptationParameters",
            "max_iterations must be greater than zero.");
    }

    m_minEedfDecay = minDecayDecades;
    m_maxEedfDecay = maxDecayDecades;
    m_gridUpdateFactor = updateFactor;
    m_maxGridAdaptIterations = maxIterations;
    m_maxwellianReset = maxwellianReset;
}

void EEDFTwoTermApproximation::updateGrid(double maxEnergy)
{
    if (!std::isfinite(maxEnergy) || maxEnergy <= 0.0) {
        throw CanteraError("EEDFTwoTermApproximation::updateGrid",
            "Maximum grid energy must be finite and greater than zero.");
    }

    m_kTeMax = maxEnergy;

    if (m_gridType == "linear") {
        setLinearGrid(m_kTeMax, m_initialGridCells);
    } else if (m_gridType == "quadratic") {
        setQuadraticGrid(m_kTeMax, m_initialGridCells);
    } else if (m_gridType == "geometric") {
        setGeometricGrid(m_kTeMax, m_initialGridCells, m_geometricRatio);
    } else {
        throw CanteraError("EEDFTwoTermApproximation::updateGrid",
            "Unknown energy grid type '{}'.", m_gridType);
    }

    m_has_EEDF = false;
}

}
