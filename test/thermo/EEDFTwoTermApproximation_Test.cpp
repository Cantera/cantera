// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#include "gtest/gtest.h"
#include "gmock/gmock.h"
#include "cantera/base/Solution.h"
#include "cantera/base/ctexceptions.h"
#include "cantera/thermo/PlasmaPhase.h"
#include "cantera/thermo/EEDFTwoTermApproximation.h"
#include "cantera/numerics/eigen_dense.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace Cantera
{

class EEDFTwoTermApproximation_Test
    : public testing::Test, protected EEDFTwoTermApproximation
{
protected:
    EEDFTwoTermApproximation_Test()
        : EEDFTwoTermApproximation(nullptr)
    {
    }
};

TEST_F(EEDFTwoTermApproximation_Test, maxwellianLogarithmicSlope)
{
    // Use a non-uniform energy grid to cover boundary and interior points.
    m_points = 5;
    m_gridCenter.resize(m_points);
    m_gridCenter << 0.25, 1.0, 2.5, 5.0, 9.0;

    // For a Maxwellian distribution, -d(log(f0))/d(epsilon) = 1/kTe.
    const double kTe = 2.0; // eV
    Eigen::VectorXd f0 = (-m_gridCenter.array() / kTe).exp();

    auto g = vector_g(f0);

    ASSERT_EQ(g.size(), m_points);
    for (size_t i = 0; i < m_points; i++) {
        EXPECT_NEAR(g[i], 1.0 / kTe, 1e-12) << "Grid point " << i;
    }
}

class EEDFGrowth_Test : public EEDFTwoTermApproximation_Test
{
protected:
    void SetUp() override
    {
        sol = newSolution("air-plasma.yaml", "", "none");
        phase = std::dynamic_pointer_cast<PlasmaPhase>(sol->thermo());
        ASSERT_TRUE(phase);

        m_phase = phase.get();

        phase->setState_TPX(300.0, OneAtm, "N2:1.0");
        phase->setReducedElectricField(200e-21);

        initSpeciesIndexCrossSections();

        m_negativeElasticCrossSectionWarningsIssued.assign(
            phase->nSpecies(), false);
    }

    void prepareTransport(double maxEnergy = 40.0)
    {
        setLinearGrid(maxEnergy, 101);
        updateMoleFractions();
        updateCrossSections();
    }

    void prepareFlux(double sigma, double elastic)
    {
        setGrowthModel("none");
        setLinearGrid(80.0, 2);

        m_totalCrossSectionEdge.assign(m_points + 1, sigma);
        m_totalCrossSectionCenter.assign(m_points, sigma);
        m_sigmaElastic.assign(m_points, elastic);
    }

    shared_ptr<Solution> sol;
    shared_ptr<PlasmaPhase> phase;
};

TEST_F(EEDFGrowth_Test, growthTransportCoefficients)
{
    prepareTransport();

    setMaxwellianDistribution(5.0);
    const Eigen::VectorXd f0 = m_f0;

    ASSERT_GT(netProductionFrequency(f0), 0.0);

    const double muTemporal = electronMobility(f0);
    const double DTemporal = electronDiffusivity(f0);

    setGrowthModel("spatial");

    const double muSpatial = electronMobility(f0);
    const double DSpatial = electronDiffusivity(f0);

    EXPECT_GT(muTemporal, 0.0);
    EXPECT_GT(DTemporal, 0.0);
    EXPECT_GT(muSpatial, muTemporal);
    EXPECT_GT(DSpatial, DTemporal);

    setGrowthModel("none");

    EXPECT_DOUBLE_EQ(netProductionFrequency(f0), 0.0);
    EXPECT_DOUBLE_EQ(electronMobility(f0), muSpatial);
    EXPECT_DOUBLE_EQ(electronDiffusivity(f0), DSpatial);
}

TEST_F(EEDFGrowth_Test, spatialGrowthOperator)
{
    setGrowthModel("spatial");
    prepareTransport();

    setMaxwellianDistribution(5.0);
    const Eigen::VectorXd f0 = m_f0;

    const double sigma = 2e-19;

    // Use a constant momentum-transfer cross section and no elastic
    // energy transfer to isolate the spatial growth terms.
    m_totalCrossSectionCenter.assign(m_points, sigma);
    m_totalCrossSectionEdge.assign(m_points + 1, sigma);
    m_sigmaElastic.assign(m_points, 0.0);

    const double nu = netProductionFrequency(f0);
    const double mu = electronMobility(f0);
    const double D = electronDiffusivity(f0);
    const double N = phase->molarDensity() * Avogadro;

    ASSERT_GT(nu, 0.0);
    ASSERT_GT(mu, 0.0);
    ASSERT_GT(D, 0.0);

    // Select a field twice the critical field for spatial growth.
    const double criticalDrift = std::sqrt(4.0 * D * nu * N);
    phase->setElectricField(2.0 * criticalDrift / mu);

    const double EN = phase->reducedElectricField();

    // At twice the critical field, the smaller root has this closed form.
    const double alpha = (2.0 - std::sqrt(3.0))
        * criticalDrift / (2.0 * D * N);

    const auto A = matrix_A(f0);

    // With constant sigma and no elastic convection, the spatial
    // contribution gives z = -2 * alpha * deltaEnergy / (E/N).
    const double h = m_gridCenter[1] - m_gridCenter[0];
    const double expectedRatio = std::exp(2.0 * alpha * h / EN);

    ASSERT_NE(A.coeff(1, 0), 0.0);

    EXPECT_NEAR(
        A.coeff(0, 1) / A.coeff(1, 0),
        expectedRatio, 1e-12 * expectedRatio);

    // The convection-diffusion operator has zero column sums.
    // The remaining column sum must equal the integrated growth term.
    for (size_t i = 0; i < m_points; i++) {
        SCOPED_TRACE(i);

        const double width = m_gridEdge[i + 1] - m_gridEdge[i];

        const double expected = alpha * m_gamma / (3.0 * sigma)
            * width * (EN - alpha * m_gridCenter[i]);

        double sum = 0.0;
        double scale = 0.0;

        for (Eigen::SparseMatrix<double>::InnerIterator it(A, i); it; ++it) {
            sum += it.value();
            scale += std::abs(it.value());
        }

        EXPECT_NEAR(sum, expected, 1e-12 * scale);
    }
}

TEST_F(EEDFGrowth_Test, negativeTownsendDiscriminant)
{
    setGrowthModel("spatial");
    prepareTransport();

    const Eigen::VectorXd f0 = Eigen::VectorXd::Ones(m_points);

    ASSERT_GT(netProductionFrequency(f0), 0.0);
    ASSERT_GT(electronDiffusivity(f0), 0.0);
    ASSERT_DOUBLE_EQ(electronMobility(f0), 0.0);

    EXPECT_THAT(
        [&]() { matrix_A(f0); },
        testing::ThrowsMessage<CanteraError>(
            testing::HasSubstr("Negative discriminant")));
}

TEST_F(EEDFGrowth_Test, invalidSpatialGrowthParameters)
{
    setGrowthModel("spatial");
    prepareTransport();

    setMaxwellianDistribution(5.0);
    const Eigen::VectorXd f0 = m_f0;

    phase->setElectricField(-1.0);

    EXPECT_THAT(
        [&]() { matrix_A(f0); },
        testing::ThrowsMessage<CanteraError>(
            testing::HasSubstr("Spatial growth requires")));

    ASSERT_GT(electronMobility(f0), 0.0);

    phase->setElectricField(std::numeric_limits<double>::max());

    EXPECT_THAT(
        [&]() { matrix_A(f0); },
        testing::ThrowsMessage<CanteraError>(
            testing::HasSubstr("Non-finite discriminant")));
}

TEST_F(EEDFGrowth_Test, zeroSpatialGrowth)
{
    setGrowthModel("spatial");
    prepareTransport(10.0);

    setMaxwellianDistribution(2.0);
    const Eigen::VectorXd f0 = m_f0;

    ASSERT_DOUBLE_EQ(netProductionFrequency(f0), 0.0);

    // A zero cross section at zero energy must not enter the spatial
    // growth term when the Townsend coefficient is zero.
    m_totalCrossSectionEdge.front() = 0.0;

    const Eigen::MatrixXd spatial = matrix_A(f0);

    setGrowthModel("none");

    const Eigen::MatrixXd reference = matrix_A(f0);

    EXPECT_TRUE(spatial.allFinite());
    EXPECT_TRUE(spatial.isApprox(reference, 1e-12));
}

TEST_F(EEDFGrowth_Test, scharfetterGummelCoefficients)
{
    const double sigma = 2e-19;
    const double h = 40.0;
    const double energy = 40.0;
    const double kT = Boltzmann * phase->temperature() / ElectronCharge;
    const double EN = phase->reducedElectricField();

    const double fieldDiffusion =
        m_gamma / 3.0 * EN * EN * energy / sigma;

    const Eigen::VectorXd f0 = Eigen::VectorXd::Ones(2);

    for (double z : {
        0.0, 1e-18, -1e-18, 1.0, -1.0,
        1000.0, -1000.0, -2000.0
    }) {
        SCOPED_TRACE(z);

        // D = fieldDiffusion - kT * W.
        // Select W to obtain the prescribed Peclet number.
        const double W = z * fieldDiffusion / (h + z * kT);
        const double elastic = -W / (m_gamma * energy * energy);
        const double D = fieldDiffusion - kT * W;

        prepareFlux(sigma, elastic);

        const auto A = matrix_A(f0);

        double expected0;
        double expected1;

        if (std::abs(z) < 1e-15) {
            // Pure diffusion limit.
            expected0 = D / h;
            expected1 = -D / h;
        } else if (z > 500.0) {
            // Positive Peclet number limit.
            expected0 = W;
            expected1 = 0.0;
        } else if (z < -500.0) {
            // Negative Peclet number limit.
            expected0 = 0.0;
            expected1 = W;
        } else {
            // Original formula, well-conditioned for moderate z.
            expected0 = W / (1.0 - std::exp(-z));
            expected1 = W / (1.0 - std::exp(z));
        }

        const double scale = std::max(
            std::abs(W), std::abs(D / h));

        const double tolerance = 1e-12 * scale;

        EXPECT_NEAR(A.coeff(0, 0), expected0, tolerance);
        EXPECT_NEAR(A.coeff(0, 1), expected1, tolerance);
        EXPECT_NEAR(A.coeff(1, 0), -expected0, tolerance);
        EXPECT_NEAR(A.coeff(1, 1), -expected1, tolerance);
    }
}

TEST_F(EEDFGrowth_Test, invalidEnergyDiffusion)
{
    const Eigen::VectorXd f0 = Eigen::VectorXd::Ones(2);

    prepareFlux(2e-19, 0.0);

    phase->setElectricField(0.0);

    EXPECT_THAT(
        [&]() { matrix_A(f0); },
        testing::ThrowsMessage<CanteraError>(
            testing::HasSubstr(
                "Zero or non-finite energy-space diffusion")));

    phase->setElectricField(200e-21
        * phase->molarDensity() * Avogadro);

    prepareFlux(0.0, 0.0);

    EXPECT_THAT(
        [&]() { matrix_A(f0); },
        testing::ThrowsMessage<CanteraError>(
            testing::HasSubstr(
                "Zero or non-finite energy-space diffusion")));

    phase->setElectricField(
        std::numeric_limits<double>::infinity());

    EXPECT_THAT(
        [&]() { matrix_A(f0); },
        testing::ThrowsMessage<CanteraError>(
            testing::HasSubstr("Invalid number density")));
}

}
