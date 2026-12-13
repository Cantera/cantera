// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#include "gtest/gtest.h"
#include "cantera/thermo/EEDFTwoTermApproximation.h"
#include "cantera/numerics/eigen_dense.h"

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

}
