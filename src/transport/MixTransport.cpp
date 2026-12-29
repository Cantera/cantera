/**
 *  @file MixTransport.cpp
 *  Mixture-averaged transport properties for ideal gas mixtures.
 */

// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#include "cantera/transport/MixTransport.h"
#include "cantera/base/stringUtils.h"
#include "cantera/thermo/ThermoPhase.h"
#include "cantera/base/utilities.h"

namespace Cantera
{

void MixTransport::init(shared_ptr<ThermoPhase> thermo, int mode)
{
    GasTransport::init(thermo, mode);
    m_cond.resize(m_nsp);
    m_dt_T.resize(m_nsp, m_nsp, 0.0);
    m_dt_T_ok = false;
    m_cstar_groups_ok = false;
    m_stateMFNumber = -1;
}

void MixTransport::invalidateCache()
{
    GasTransport::invalidateCache();
    m_spcond_ok = false;
    m_condmix_ok = false;
    m_dt_T_ok = false;
    m_cstar_groups_ok = false;
    m_stateMFNumber = -1;
}

void MixTransport::buildCstarGroups()
{
    m_cstar_groups.clear();
    if (m_nsp < 2) {
        m_cstar_groups_ok = true;
        return;
    }

    const size_t n_polys = m_cstar_poly.size();
    vector<int> group_index(n_polys, -1);
    size_t max_group_size = 0;

    for (size_t k = 0; k < m_nsp - 1; ++k) {
        for (size_t j = k + 1; j < m_nsp; ++j) {
            int ipoly = m_poly[k][j];
            int gidx = group_index[ipoly];
            if (gidx < 0) {
                gidx = static_cast<int>(m_cstar_groups.size());
                group_index[ipoly] = gidx;
                m_cstar_groups.emplace_back();
                m_cstar_groups.back().ipoly = ipoly;
            }
            auto& grp = m_cstar_groups[gidx];
            grp.k_idx.push_back(k);
            grp.j_idx.push_back(j);
            grp.log_eps_k.push_back(std::log(m_epsilon(k, j) / Boltzmann));
            grp.inv_mw_sum.push_back(1.0 / (m_mw[k] + m_mw[j]));
            if (grp.k_idx.size() > max_group_size) {
                max_group_size = grp.k_idx.size();
            }
        }
    }
    m_cstar_buf.resize(max_group_size);
    m_cstar_groups_ok = true;
}

void MixTransport::updateThermalDiff_T()
{
    if (!m_cstar_groups_ok) {
        buildCstarGroups();
    }
    if (m_dt_T.nRows() != m_nsp) {
        m_dt_T.resize(m_nsp, m_nsp, 0.0);
    }
    for (size_t k = 0; k < m_nsp; ++k) {
        m_dt_T(k, k) = 0.0;
    }

    const double logt = m_logt;
    double* cbuf = m_cstar_buf.data();

    for (const auto& grp : m_cstar_groups) {
        const size_t n = grp.k_idx.size();
        const double* log_eps = grp.log_eps_k.data();
        const double* inv_mw = grp.inv_mw_sum.data();
        const double* c = m_cstar_poly[grp.ipoly].data();

        if (m_mode == CK_Mode) {
            const double c0 = c[0], c1 = c[1], c2 = c[2], c3 = c[3];
            const double c4 = c[4], c5 = c[5], c6 = c[6];
            for (size_t idx = 0; idx < n; ++idx) {
                double x = logt - log_eps[idx];
                double Cstar = (((((c6 * x + c5) * x + c4) * x + c3) * x +
                                  c2) * x + c1) * x + c0;
                cbuf[idx] = (1.2 * Cstar - 1.0) * inv_mw[idx];
            }
        } else {
            const double c0 = c[0], c1 = c[1], c2 = c[2], c3 = c[3];
            const double c4 = c[4], c5 = c[5], c6 = c[6], c7 = c[7], c8 = c[8];
            for (size_t idx = 0; idx < n; ++idx) {
                double x = logt - log_eps[idx];
                double Cstar = (((((((c8 * x + c7) * x + c6) * x + c5) * x +
                                    c4) * x + c3) * x + c2) * x + c1) * x + c0;
                cbuf[idx] = (1.2 * Cstar - 1.0) * inv_mw[idx];
            }
        }

        const size_t* ks = grp.k_idx.data();
        const size_t* js = grp.j_idx.data();
        for (size_t idx = 0; idx < n; ++idx) {
            size_t k = ks[idx];
            size_t j = js[idx];
            double val = cbuf[idx] * m_rbdiff(k, j);
            m_dt_T(k, j) = val;
            m_dt_T(j, k) = val;
        }
    }
    m_dt_T_ok = true;
}

void MixTransport::getMobilities(span<double> mobil)
{
    checkArraySize("MixTransport::getMobilities", mobil.size(), m_nsp);
    getMixDiffCoeffs(m_spwork);
    double c1 = ElectronCharge / (Boltzmann * m_temp);
    for (size_t k = 0; k < m_nsp; k++) {
        mobil[k] = c1 * m_spwork[k];
    }
}

double MixTransport::thermalConductivity()
{
    update_T();
    update_C();
    if (!m_spcond_ok) {
        updateCond_T();
    }
    if (!m_condmix_ok) {
        double sum1 = 0.0, sum2 = 0.0;
        for (size_t k = 0; k < m_nsp; k++) {
            sum1 += m_molefracs[k] * m_cond[k];
            sum2 += m_molefracs[k] / m_cond[k];
        }
        m_lambda = 0.5*(sum1 + 1.0/sum2);
        m_condmix_ok = true;
    }
    return m_lambda;
}

void MixTransport::getThermalDiffCoeffs(span<double> dt)
{
    checkArraySize("MixTransport::getThermalDiffCoeffs", dt.size(), m_nsp);
    update_T();
    update_C();
    if (!m_bindiff_ok) {
        updateDiff_T();
    }
    if (!m_viscwt_ok) {
        updateViscosity_T();
    }
    if (!m_dt_T_ok) {
        updateThermalDiff_T();
    }

    auto y = m_thermo->massFractions();

    if (m_diffwork1.size() != m_nsp) {
        m_diffwork1.resize(m_nsp);
        m_diffwork2.resize(m_nsp);
    }

    // Compute (m_phi * m_molefracs) via BLAS/Eigen DGEMV
    multiply(m_phi, m_molefracs, m_diffwork1);

    vector<double>& a = m_spwork;
    for (size_t k = 0; k < m_nsp; ++k) {
        if (y[k] < Tiny) {
            a[k] = 0.0;
        } else {
            double lambda_mono_k = (15.0 / 4.0) * m_visc[k] / m_mw[k];
            double sum = m_diffwork1[k] - m_molefracs[k] * m_phi(k, k);
            a[k] = lambda_mono_k / (1.0 + 1.065 * sum / m_molefracs[k]);
        }
    }

    // Compute dt[k] = p * (y[k] * (m_dt_T * a)[k] - a[k] * (m_dt_T * y)[k])
    multiply(m_dt_T, a, m_diffwork1);
    multiply(m_dt_T, y, m_diffwork2);

    double p = m_thermo->pressure();
    for (size_t k = 0; k < m_nsp; ++k) {
        dt[k] = p * (y[k] * m_diffwork1[k] - a[k] * m_diffwork2[k]);
    }

    vector<double>& Dm = m_spwork;
    getMixDiffCoeffs(Dm);

    double mmw = m_thermo->meanMolecularWeight();
    double norm = 0.0;
    for (size_t k = 0; k < m_nsp; ++k) {
        dt[k] *= Dm[k] * m_mw[k] * mmw;
        norm += dt[k];
    }

    // ensure that the sum of all Soret diffusion coefficients is zero
    for (size_t k = 0; k < m_nsp; ++k) {
        dt[k] -= y[k] * norm;
    }
}

void MixTransport::getSpeciesFluxes(size_t ndim, span<const double> grad_T,
                                    size_t ldx, span<const double> grad_X,
                                    size_t ldf, span<double> fluxes)
{
    checkArraySize("MixTransport::getSpeciesFluxes: grad_T", grad_T.size(), ndim);
    if (ldx < m_nsp) {
        throw CanteraError("MixTransport::getSpeciesFluxes", "ldx is too small");
    }
    checkArraySize("MixTransport::getSpeciesFluxes: grad_X", grad_X.size(), ldx * ndim);
    if (ldf < m_nsp) {
        throw CanteraError("MixTransport::getSpeciesFluxes", "ldf is too small");
    }
    checkArraySize("MixTransport::getSpeciesFluxes: fluxes", fluxes.size(), ldf * ndim);
    update_T();
    update_C();
    getMixDiffCoeffs(m_spwork);
    auto mw = m_thermo->molecularWeights();
    auto y = m_thermo->massFractions();
    double neg_rhon = -m_thermo->molarDensity();
    for (size_t n = 0; n < ndim; n++) {
        const double* gx = grad_X.data() + n * ldx;
        double* fx = fluxes.data() + n * ldf;
        double sum = 0.0;
        for (size_t k = 0; k < m_nsp; k++) {
            double fk = neg_rhon * mw[k] * m_spwork[k] * gx[k];
            fx[k] = fk;
            sum += fk;
        }
        // add correction flux to enforce sum to zero
        for (size_t k = 0; k < m_nsp; k++) {
            fx[k] -= y[k] * sum;
        }
    }
}

void MixTransport::update_T()
{
    double t = m_thermo->temperature();
    if (t == m_temp && m_nsp == m_thermo->nSpecies()) {
        return;
    }
    GasTransport::update_T();
    // temperature has changed, so polynomial fits will need to be redone.
    m_spcond_ok = false;
    m_bindiff_ok = false;
    m_condmix_ok = false;
    m_dt_T_ok = false;
}

void MixTransport::update_C()
{
    int mfNum = m_thermo->stateMFNumber();
    if (mfNum == m_stateMFNumber && m_nsp == m_thermo->nSpecies()) {
        return;
    }
    m_stateMFNumber = mfNum;
    // signal that concentration-dependent quantities will need to be recomputed
    // before use, and update the local mole fractions.
    m_visc_ok = false;
    m_condmix_ok = false;
    m_thermo->getMoleFractions(m_molefracs);

    // add an offset to avoid a pure species condition
    for (size_t k = 0; k < m_nsp; k++) {
        m_molefracs[k] = std::max(Tiny, m_molefracs[k]);
    }
}

void MixTransport::updateCond_T()
{
    if (m_mode == CK_Mode) {
        for (size_t k = 0; k < m_nsp; k++) {
            m_cond[k] = exp(dot4(m_polytempvec, m_condcoeffs[k]));
        }
    } else {
        for (size_t k = 0; k < m_nsp; k++) {
            m_cond[k] = m_sqrt_t * dot5(m_polytempvec, m_condcoeffs[k]);
        }
    }
    m_spcond_ok = true;
    m_condmix_ok = false;
}

}
