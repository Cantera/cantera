//! @file GasTransport.cpp

// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#include "cantera/transport/GasTransport.h"
#include "MMCollisionInt.h"
#include "cantera/base/stringUtils.h"
#include "cantera/numerics/polyfit.h"
#include "cantera/transport/TransportData.h"
#include "cantera/thermo/ThermoPhase.h"
#include "cantera/thermo/Species.h"
#include "cantera/base/utilities.h"
#include "cantera/base/global.h"

namespace Cantera
{

//! polynomial degree used for fitting collision integrals
//! except in CK mode, where the degree is 6.
#define COLL_INT_POLY_DEGREE 8

GasTransport::GasTransport() :
    m_polytempvec(5)
{
}

void GasTransport::update_T()
{
    if (m_thermo->nSpecies() != m_nsp) {
        // Rebuild data structures if number of species has changed
        init(m_thermo, m_mode);
    }

    double T = m_thermo->temperature();
    if (T == m_temp) {
        return;
    }

    m_temp = T;
    m_kbt = Boltzmann * m_temp;
    m_logt = log(m_temp);
    m_sqrt_t = sqrt(m_temp);
    m_t14 = sqrt(m_sqrt_t);

    // compute powers of log(T)
    m_polytempvec[0] = 1.0;
    m_polytempvec[1] = m_logt;
    m_polytempvec[2] = m_logt*m_logt;
    m_polytempvec[3] = m_logt*m_logt*m_logt;
    m_polytempvec[4] = m_logt*m_logt*m_logt*m_logt;

    // temperature has changed, so polynomial fits will need to be redone
    m_visc_ok = false;
    m_spvisc_ok = false;
    m_viscwt_ok = false;
    m_bindiff_ok = false;
}

double GasTransport::viscosity()
{
    update_T();
    update_C();

    if (m_visc_ok) {
        return m_viscmix;
    }

    double vismix = 0.0;
    // update m_visc and m_phi if necessary
    if (!m_viscwt_ok) {
        updateViscosity_T();
    }

    multiply(m_phi, m_molefracs, m_spwork);

    for (size_t k = 0; k < m_nsp; k++) {
        vismix += m_molefracs[k] * m_visc[k]/m_spwork[k]; //denom;
    }
    m_viscmix = vismix;
    m_visc_ok = true;
    return vismix;
}

void GasTransport::initViscosityFactors()
{
    m_inv_sqrt8_wratkj1.resize(m_nsp, m_nsp, 0.0);
    m_inv_sqvisc.resize(m_nsp);
    m_visc_over_mw.resize(m_nsp);
    m_mw_over_visc.resize(m_nsp);
    const double inv_sqrt8 = 1.0 / sqrt(8.0);
    for (size_t j = 0; j < m_nsp; j++) {
        for (size_t k = j; k < m_nsp; k++) {
            m_inv_sqrt8_wratkj1(k, j) = inv_sqrt8 / m_wratkj1(j, k);
        }
    }
}

void GasTransport::updateViscosity_T()
{
    if (!m_spvisc_ok) {
        updateSpeciesViscosities();
    }
    if (m_inv_sqrt8_wratkj1.nRows() != m_nsp) {
        initViscosityFactors();
    }

    for (size_t k = 0; k < m_nsp; k++) {
        m_inv_sqvisc[k] = 1.0 / m_sqvisc[k];
        m_visc_over_mw[k] = m_visc[k] / m_mw[k];
        m_mw_over_visc[k] = m_mw[k] / m_visc[k];
    }

    // see Eq. (9-5.14) of Poling et al. (2001)
    for (size_t j = 0; j < m_nsp; j++) {
        const double inv_sqv_j = m_inv_sqvisc[j];
        const double v_over_mw_j = m_visc_over_mw[j];
        const double* wrat_col = &m_wratjk(0, j);
        const double* inv_w_col = &m_inv_sqrt8_wratkj1(0, j);
        double* phi_col = &m_phi(0, j);
        phi_col[j] = 1.0;
        for (size_t k = j + 1; k < m_nsp; k++) {
            // Note that m_wratjk(k,j) holds the square root of m_wratjk(j,k)!
            double factor1 = 1.0 + (m_sqvisc[k] * inv_sqv_j) * wrat_col[k];
            double phi_kj = (factor1 * factor1) * inv_w_col[k];
            phi_col[k] = phi_kj;
            m_phi(j, k) = phi_kj * (v_over_mw_j * m_mw_over_visc[k]);
        }
    }
    m_viscwt_ok = true;
}

void GasTransport::updateSpeciesViscosities()
{
    update_T();
    if (m_mode == CK_Mode) {
        for (size_t k = 0; k < m_nsp; k++) {
            m_visc[k] = exp(dot4(m_polytempvec, m_visccoeffs[k]));
            m_sqvisc[k] = sqrt(m_visc[k]);
        }
    } else {
        for (size_t k = 0; k < m_nsp; k++) {
            // the polynomial fit is done for sqrt(visc/sqrt(T))
            m_sqvisc[k] = m_t14 * dot5(m_polytempvec, m_visccoeffs[k]);
            m_visc[k] = (m_sqvisc[k] * m_sqvisc[k]);
        }
    }
    m_spvisc_ok = true;
}

void GasTransport::packDiffCoeffs()
{
    const size_t npairs = m_diffcoeffs.size();
    const size_t ncoeffs = (m_mode == CK_Mode) ? 4 : 5;
    for (size_t c = 0; c < ncoeffs; c++) {
        m_diffcoeffs_soa[c].resize(npairs);
    }
    for (size_t ic = 0; ic < npairs; ic++) {
        const auto& coeffs = m_diffcoeffs[ic];
        for (size_t c = 0; c < ncoeffs; c++) {
            m_diffcoeffs_soa[c][ic] = coeffs[c];
        }
    }
    m_bdiff_pair_buf.resize(npairs);
    m_rbdiff_pair_buf.resize(npairs);
    m_diffcoeffs_soa_ok = true;
}

void GasTransport::updateDiff_T()
{
    update_T();
    const size_t npairs = m_diffcoeffs.size();
    if (!m_diffcoeffs_soa_ok || m_diffcoeffs_soa[0].size() != npairs) {
        packDiffCoeffs();
    }
    if (m_rbdiff.nRows() != m_nsp) {
        m_rbdiff.resize(m_nsp, m_nsp, 0.0);
    }

    // evaluate binary diffusion coefficients at unit pressure
    const double t0 = m_polytempvec[0];
    const double t1 = m_polytempvec[1];
    const double t2 = m_polytempvec[2];
    const double t3 = m_polytempvec[3];
    const double* c0 = m_diffcoeffs_soa[0].data();
    const double* c1 = m_diffcoeffs_soa[1].data();
    const double* c2 = m_diffcoeffs_soa[2].data();
    const double* c3 = m_diffcoeffs_soa[3].data();
    double* bbuf = m_bdiff_pair_buf.data();
    double* rbuf = m_rbdiff_pair_buf.data();

    if (m_mode == CK_Mode) {
        for (size_t ic = 0; ic < npairs; ic++) {
            double val = exp(t0 * c0[ic] + t1 * c1[ic] + t2 * c2[ic] + t3 * c3[ic]);
            bbuf[ic] = val;
            rbuf[ic] = 1.0 / val;
        }
    } else {
        const double t4 = m_polytempvec[4];
        const double* c4 = m_diffcoeffs_soa[4].data();
        const double t15 = m_temp * m_sqrt_t;
        for (size_t ic = 0; ic < npairs; ic++) {
            double val = t15 * (t0 * c0[ic] + t1 * c1[ic] + t2 * c2[ic]
                                + t3 * c3[ic] + t4 * c4[ic]);
            bbuf[ic] = val;
            rbuf[ic] = 1.0 / val;
        }
    }

    size_t ic = 0;
    for (size_t i = 0; i < m_nsp; i++) {
        m_bdiff(i, i) = bbuf[ic];
        m_rbdiff(i, i) = 0.0;
        ic++;
        for (size_t j = i + 1; j < m_nsp; j++) {
            double bd = bbuf[ic];
            double rbd = rbuf[ic];
            m_bdiff(i, j) = bd;
            m_bdiff(j, i) = bd;
            m_rbdiff(i, j) = rbd;
            m_rbdiff(j, i) = rbd;
            ic++;
        }
    }
    m_bindiff_ok = true;
}

void GasTransport::getBinaryDiffCoeffs(const size_t ld, span<double> d)
{
    update_T();
    // if necessary, evaluate the binary diffusion coefficients from the polynomial fits
    if (!m_bindiff_ok) {
        updateDiff_T();
    }
    if (ld < m_nsp) {
        throw CanteraError("GasTransport::getBinaryDiffCoeffs", "ld is too small");
    }
    checkArraySize("GasTransport::getBinaryDiffCoeffs", d.size(), ld * m_nsp);
    double rp = 1.0/m_thermo->pressure();
    for (size_t i = 0; i < m_nsp; i++) {
        for (size_t j = 0; j < m_nsp; j++) {
            d[ld*j + i] = rp * m_bdiff(i,j);
        }
    }
}

void GasTransport::getMixDiffCoeffs(span<double> d)
{
    checkArraySize("GasTransport::getMixDiffCoeffs", d.size(), m_nsp);
    update_T();
    update_C();

    // update the binary diffusion coefficients if necessary
    if (!m_bindiff_ok) {
        updateDiff_T();
    }

    double mmw = m_thermo->meanMolecularWeight();
    double p = m_thermo->pressure();
    if (m_nsp == 1) {
        d[0] = m_bdiff(0,0) / p;
    } else {
        multiply(m_rbdiff, m_molefracs, d);
        const double rp = 1.0 / p;
        const double inv_p_mmw = rp / mmw;
        for (size_t k = 0; k < m_nsp; k++) {
            double sum2 = d[k];
            if (sum2 <= 0.0) {
                d[k] = m_bdiff(k, k) * rp;
            } else {
                d[k] = (mmw - m_molefracs[k] * m_mw[k]) * inv_p_mmw / sum2;
            }
        }
    }
}

void GasTransport::getMixDiffCoeffsMole(span<double> d)
{
    checkArraySize("GasTransport::getMixDiffCoeffsMole", d.size(), m_nsp);
    update_T();
    update_C();

    // update the binary diffusion coefficients if necessary
    if (!m_bindiff_ok) {
        updateDiff_T();
    }

    double p = m_thermo->pressure();
    if (m_nsp == 1) {
        d[0] = m_bdiff(0,0) / p;
    } else {
        multiply(m_rbdiff, m_molefracs, d);
        const double rp = 1.0 / p;
        for (size_t k = 0; k < m_nsp; k++) {
            double sum2 = d[k];
            if (sum2 <= 0.0) {
                d[k] = m_bdiff(k, k) * rp;
            } else {
                d[k] = (1.0 - m_molefracs[k]) * rp / sum2;
            }
        }
    }
}

void GasTransport::getMixDiffCoeffsMass(span<double> d)
{
    checkArraySize("GasTransport::getMixDiffCoeffsMass", d.size(), m_nsp);
    update_T();
    update_C();

    // update the binary diffusion coefficients if necessary
    if (!m_bindiff_ok) {
        updateDiff_T();
    }

    double mmw = m_thermo->meanMolecularWeight();
    double p = m_thermo->pressure();

    if (m_nsp == 1) {
        d[0] = m_bdiff(0,0) / p;
    } else {
        if (m_diffwork1.size() != m_nsp) {
            m_diffwork1.resize(m_nsp);
            m_diffwork2.resize(m_nsp);
        }
        for (size_t i = 0; i < m_nsp; i++) {
            m_diffwork1[i] = m_molefracs[i] * m_mw[i];
        }
        multiply(m_rbdiff, m_molefracs, d);
        multiply(m_rbdiff, m_diffwork1, m_diffwork2);
        for (size_t k = 0; k < m_nsp; k++) {
            double delta_mw = mmw - m_mw[k] * m_molefracs[k];
            d[k] = delta_mw / std::max(Tiny, p * (delta_mw * d[k] + m_molefracs[k] * m_diffwork2[k]));
        }
    }
}

void GasTransport::init(shared_ptr<ThermoPhase> thermo, int mode)
{
    m_thermo = thermo;
    m_nsp = m_thermo->nSpecies();
    m_mode = mode;

    // set up Monchick and Mason collision integrals
    setupCollisionParameters();
    setupCollisionIntegral();

    m_molefracs.resize(m_nsp);
    m_spwork.resize(m_nsp);
    m_diffwork1.resize(m_nsp);
    m_diffwork2.resize(m_nsp);
    m_visc.resize(m_nsp);
    m_sqvisc.resize(m_nsp);
    m_phi.resize(m_nsp, m_nsp, 0.0);
    m_bdiff.resize(m_nsp, m_nsp);
    m_rbdiff.resize(m_nsp, m_nsp, 0.0);

    // make a local copy of the molecular weights
    m_mw.resize(m_nsp);
    m_thermo->getMolecularWeights(m_mw);

    m_wratjk.resize(m_nsp, m_nsp, 0.0);
    m_wratkj1.resize(m_nsp, m_nsp, 0.0);
    for (size_t j = 0; j < m_nsp; j++) {
        for (size_t k = j; k < m_nsp; k++) {
            m_wratjk(j,k) = sqrt(m_mw[j]/m_mw[k]);
            m_wratjk(k,j) = sqrt(m_wratjk(j,k));
            m_wratkj1(j,k) = sqrt(1.0 + m_mw[k]/m_mw[j]);
        }
    }
    initViscosityFactors();
    packDiffCoeffs();
}

void GasTransport::setupCollisionParameters()
{
    m_epsilon.resize(m_nsp, m_nsp, 0.0);
    m_delta.resize(m_nsp, m_nsp, 0.0);
    m_reducedMass.resize(m_nsp, m_nsp, 0.0);
    m_dipole.resize(m_nsp, m_nsp, 0.0);
    m_diam.resize(m_nsp, m_nsp, 0.0);
    m_crot.resize(m_nsp);
    m_zrot.resize(m_nsp);
    m_polar.resize(m_nsp, false);
    m_alpha.resize(m_nsp, 0.0);
    m_poly.resize(m_nsp);
    m_star_poly_uses_actualT.resize(m_nsp);
    m_sigma.resize(m_nsp);
    m_eps.resize(m_nsp);
    m_w_ac.resize(m_nsp);
    m_disp.resize(m_nsp, 0.0);
    m_quad_polar.resize(m_nsp, 0.0);

    auto mw = m_thermo->molecularWeights();
    getTransportData();

    for (size_t i = 0; i < m_nsp; i++) {
        m_poly[i].resize(m_nsp);
        m_star_poly_uses_actualT[i].resize(m_nsp);
    }

    double f_eps, f_sigma;

    for (size_t i = 0; i < m_nsp; i++) {
        for (size_t j = i; j < m_nsp; j++) {
            // the reduced mass
            m_reducedMass(i,j) = mw[i] * mw[j] / (Avogadro * (mw[i] + mw[j]));

            // hard-sphere diameter for (i,j) collisions
            m_diam(i,j) = 0.5*(m_sigma[i] + m_sigma[j]);

            // the effective well depth for (i,j) collisions
            m_epsilon(i,j) = sqrt(m_eps[i]*m_eps[j]);

            // the effective dipole moment for (i,j) collisions
            m_dipole(i,j) = sqrt(m_dipole(i,i)*m_dipole(j,j));

            // reduced dipole moment delta* (nondimensional)
            double d = m_diam(i,j);
            m_delta(i,j) = 0.5 * m_dipole(i,j)*m_dipole(i,j)
                           / (4 * Pi * epsilon_0 * m_epsilon(i,j) * d * d * d);
            makePolarCorrections(i, j, f_eps, f_sigma);
            m_diam(i,j) *= f_sigma;
            m_epsilon(i,j) *= f_eps;

            // properties are symmetric
            m_reducedMass(j,i) = m_reducedMass(i,j);
            m_diam(j,i) = m_diam(i,j);
            m_epsilon(j,i) = m_epsilon(i,j);
            m_dipole(j,i) = m_dipole(i,j);
            m_delta(j,i) = m_delta(i,j);
        }
    }
}

void GasTransport::invalidateCache()
{
    Transport::invalidateCache();
    m_temp = Undef;
    m_visc_ok = false;
    m_spvisc_ok = false;
    m_viscwt_ok = false;
    m_bindiff_ok = false;
    m_diffcoeffs_soa_ok = false;
}

void GasTransport::setupCollisionIntegral()
{
    double tstar_min = 1.e8, tstar_max = 0.0;
    for (size_t i = 0; i < m_nsp; i++) {
        for (size_t j = i; j < m_nsp; j++) {
            // The polynomial fits of collision integrals vs. T*
            // will be done for the T* from tstar_min to tstar_max
            tstar_min = std::min(tstar_min, Boltzmann * m_thermo->minTemp()/m_epsilon(i,j));
            tstar_max = std::max(tstar_max, Boltzmann * m_thermo->maxTemp()/m_epsilon(i,j));
        }
    }
    // Chemkin fits the entire T* range in the Monchick and Mason tables,
    // so modify tstar_min and tstar_max if in Chemkin compatibility mode
    if (m_mode == CK_Mode) {
        tstar_min = 0.101;
        tstar_max = 99.9;
    }

    // initialize the collision integral calculator for the desired T* range
    MMCollisionInt integrals;
    integrals.init(tstar_min, tstar_max);
    fitCollisionIntegrals(integrals);
    // make polynomial fits
    fitProperties(integrals);
}

void GasTransport::getTransportData()
{
    for (size_t k = 0; k < m_thermo->nSpecies(); k++) {
        shared_ptr<Species> s = m_thermo->species(k);
        const GasTransportData* sptran =
            dynamic_cast<GasTransportData*>(s->transport.get());
        if (!sptran) {
            throw CanteraError("GasTransport::getTransportData",
                "Missing gas-phase transport data for species '{}'.", s->name);
        }

        if (sptran->geometry == "atom") {
            m_crot[k] = 0.0;
        } else if (sptran->geometry == "linear") {
            m_crot[k] = 1.0;
        } else if (sptran->geometry == "nonlinear") {
            m_crot[k] = 1.5;
        }

        m_sigma[k] = sptran->diameter;
        m_eps[k] = sptran->well_depth;
        m_dipole(k,k) = sptran->dipole;
        m_polar[k] = (sptran->dipole > 0);
        m_alpha[k] = sptran->polarizability;
        m_zrot[k] = sptran->rotational_relaxation;
        if (s->input.hasKey("critical-parameters") &&
            s->input["critical-parameters"].hasKey("acentric-factor"))
        {
            m_w_ac[k] = s->input["critical-parameters"]["acentric-factor"].asDouble();
        } else {
            m_w_ac[k] = sptran->acentric_factor;
        }
        m_disp[k] = sptran->dispersion_coefficient;
        m_quad_polar[k] = sptran->quadrupole_polarizability;
    }
}

void GasTransport::makePolarCorrections(size_t i, size_t j,
        double& f_eps, double& f_sigma)
{
    // no correction if both are nonpolar, or both are polar
    if (m_polar[i] == m_polar[j]) {
        f_eps = 1.0;
        f_sigma = 1.0;
        return;
    }

    // corrections to the effective diameter and well depth
    // if one is polar and one is non-polar
    size_t kp = (m_polar[i] ? i : j); // the polar one
    size_t knp = (i == kp ? j : i); // the nonpolar one
    double d3np, d3p, alpha_star, mu_p_star, xi;
    d3np = pow(m_sigma[knp],3);
    d3p = pow(m_sigma[kp],3);
    alpha_star = m_alpha[knp]/d3np;
    mu_p_star = m_dipole(kp,kp)/sqrt(4 * Pi * epsilon_0 * d3p * m_eps[kp]);
    xi = 1.0 + 0.25 * alpha_star * mu_p_star * mu_p_star *
         sqrt(m_eps[kp]/m_eps[knp]);
    f_sigma = pow(xi, -1.0/6.0);
    f_eps = xi*xi;
}

void GasTransport::fitCollisionIntegrals(MMCollisionInt& integrals)
{
    // Chemkin fits to sixth order polynomials
    int degree = (m_mode == CK_Mode ? 6 : COLL_INT_POLY_DEGREE);
    vector<double> fitlist;
    m_omega22_poly.clear();
    m_astar_poly.clear();
    m_bstar_poly.clear();
    m_cstar_poly.clear();
    for (size_t i = 0; i < m_nsp; i++) {
        for (size_t j = i; j < m_nsp; j++) {
            // Chemkin fits only delta* = 0
            double dstar = (m_mode != CK_Mode) ? m_delta(i,j) : 0.0;

            // if a fit has already been generated for delta* = m_delta(i,j),
            // then use it. Otherwise, make a new fit, and add m_delta(i,j) to
            // the list of delta* values for which fits have been done.

            // 'find' returns a pointer to end() if not found
            auto dptr = find(fitlist.begin(), fitlist.end(), dstar);
            if (dptr == fitlist.end()) {
                vector<double> ca(degree+1), cb(degree+1), cc(degree+1);
                vector<double> co22(degree+1);
                integrals.fit(degree, dstar, ca, cb, cc);
                integrals.fit_omega22(degree, dstar, co22);
                m_omega22_poly.push_back(co22);
                m_astar_poly.push_back(ca);
                m_bstar_poly.push_back(cb);
                m_cstar_poly.push_back(cc);
                m_poly[i][j] = static_cast<int>(m_astar_poly.size()) - 1;
                m_star_poly_uses_actualT[i][j] = 0;
                fitlist.push_back(dstar);
            } else {
                // delta* found in fitlist, so just point to this polynomial
                m_poly[i][j] = static_cast<int>((dptr - fitlist.begin()));
                m_star_poly_uses_actualT[i][j] = 0;
            }
            m_poly[j][i] = m_poly[i][j];
            m_star_poly_uses_actualT[j][i] = m_star_poly_uses_actualT[i][j];
        }
    }
}

void GasTransport::fitProperties(MMCollisionInt& integrals)
{
    // number of points to use in generating fit data
    const size_t np = 50;
    int degree = (m_mode == CK_Mode ? 3 : 4);
    double dt = (m_thermo->maxTemp() - m_thermo->minTemp())/(np-1);
    vector<double> tlog(np), spvisc(np), spcond(np);
    vector<double> w(np), w2(np);

    m_visccoeffs.clear();
    m_condcoeffs.clear();

    // generate array of log(t) values
    for (size_t n = 0; n < np; n++) {
        double t = m_thermo->minTemp() + dt*n;
        tlog[n] = log(t);
    }

    // vector of polynomial coefficients
    vector<double> c(degree + 1), c2(degree + 1);

    // fit the pure-species viscosity and thermal conductivity for each species
    double visc, err, relerr,
               mxerr = 0.0, mxrelerr = 0.0, mxerr_cond = 0.0, mxrelerr_cond = 0.0;
    double T_save = m_thermo->temperature();
    auto mw = m_thermo->molecularWeights();
    for (size_t k = 0; k < m_nsp; k++) {
        double tstar = Boltzmann * 298.0 / m_eps[k];
        // Scaling factor for temperature dependence of z_rot. [Kee2003] Eq.
        // 12.112 or [Kee2017] Eq. 11.115
        double fz_298 = 1.0 + pow(Pi, 1.5) / sqrt(tstar) * (0.5 + 1.0 / tstar) +
            (0.25 * Pi * Pi + 2) / tstar;

        for (size_t n = 0; n < np; n++) {
            double t = m_thermo->minTemp() + dt*n;
            m_thermo->setTemperature(t);
            vector<double> cp_R_all(m_thermo->nSpecies());
            m_thermo->getCp_R_ref(cp_R_all);
            double cp_R = cp_R_all[k];
            tstar = Boltzmann * t / m_eps[k];
            double sqrt_T = sqrt(t);
            double om22 = integrals.omega22(tstar, m_delta(k,k));
            double om11 = integrals.omega11(tstar, m_delta(k,k));

            // self-diffusion coefficient, without polar corrections
            double diffcoeff = 3.0/16.0 * sqrt(2.0 * Pi/m_reducedMass(k,k)) *
                               pow((Boltzmann * t), 1.5)/
                               (Pi * m_sigma[k] * m_sigma[k] * om11);

            // viscosity
            visc = 5.0/16.0 * sqrt(Pi * mw[k] * Boltzmann * t / Avogadro) /
                   (om22 * Pi * m_sigma[k]*m_sigma[k]);

            // thermal conductivity
            double f_int = mw[k]/(GasConstant * t) * diffcoeff/visc;
            double cv_rot = m_crot[k];
            double A_factor = 2.5 - f_int;
            double fz_tstar = 1.0 + pow(Pi, 1.5) / sqrt(tstar) * (0.5 + 1.0 / tstar) +
                (0.25 * Pi * Pi + 2) / tstar;
            double B_factor = m_zrot[k] * fz_298 / fz_tstar + 2.0/Pi * (5.0/3.0 * cv_rot + f_int);
            double c1 = 2.0/Pi * A_factor/B_factor;
            double cv_int = cp_R - 2.5 - cv_rot;
            double f_rot = f_int * (1.0 + c1);
            double f_trans = 2.5 * (1.0 - c1 * cv_rot/1.5);
            double cond = (visc/mw[k])*GasConstant*(f_trans * 1.5
                                                + f_rot * cv_rot + f_int * cv_int);

            if (m_mode == CK_Mode) {
                spvisc[n] = log(visc);
                spcond[n] = log(cond);
                w[n] = -1.0;
                w2[n] = -1.0;
            } else {
                // the viscosity should be proportional approximately to
                // sqrt(T); therefore, visc/sqrt(T) should have only a weak
                // temperature dependence. And since the mixture rule requires
                // the square root of the pure-species viscosity, fit the square
                // root of (visc/sqrt(T)) to avoid having to compute square
                // roots in the mixture rule.
                spvisc[n] = sqrt(visc/sqrt_T);

                // the pure-species conductivity scales approximately with
                // sqrt(T). Unlike the viscosity, there is no reason here to fit
                // the square root, since a different mixture rule is used.
                spcond[n] = cond/sqrt_T;
                w[n] = 1.0/(spvisc[n]*spvisc[n]);
                w2[n] = 1.0/(spcond[n]*spcond[n]);
            }
        }
        polyfit(degree, tlog, spvisc, w, c);
        polyfit(degree, tlog, spcond, w2, c2);

        // evaluate max fit errors for viscosity
        for (size_t n = 0; n < np; n++) {
            double val, fit;
            if (m_mode == CK_Mode) {
                val = exp(spvisc[n]);
                fit = exp(poly3(tlog[n], c));
            } else {
                double sqrt_T = exp(0.5*tlog[n]);
                val = sqrt_T * pow(spvisc[n],2);
                fit = sqrt_T * pow(poly4(tlog[n], c),2);
            }
            err = fit - val;
            relerr = err/val;
            mxerr = std::max(mxerr, fabs(err));
            mxrelerr = std::max(mxrelerr, fabs(relerr));
        }
        m_fittingErrors["viscosity-max-abs-error"] = mxerr;
        m_fittingErrors["viscosity-max-rel-error"] = mxrelerr;

        // evaluate max fit errors for conductivity
        for (size_t n = 0; n < np; n++) {
            double val, fit;
            if (m_mode == CK_Mode) {
                val = exp(spcond[n]);
                fit = exp(poly3(tlog[n], c2));
            } else {
                double sqrt_T = exp(0.5*tlog[n]);
                val = sqrt_T * spcond[n];
                fit = sqrt_T * poly4(tlog[n], c2);
            }
            err = fit - val;
            relerr = err/val;
            mxerr_cond = std::max(mxerr_cond, fabs(err));
            mxrelerr_cond = std::max(mxrelerr_cond, fabs(relerr));
        }
        m_visccoeffs.push_back(c);
        m_condcoeffs.push_back(c2);
        m_fittingErrors["conductivity-max-abs-error"] = mxerr_cond;
        m_fittingErrors["conductivity-max-rel-error"] = mxrelerr_cond;
    }
    m_thermo->setTemperature(T_save);
    fitDiffCoeffs(integrals);
}

void GasTransport::fitDiffCoeffs(MMCollisionInt& integrals)
{
    // number of points to use in generating fit data
    const size_t np = 50;
    int degree = (m_mode == CK_Mode ? 3 : 4);
    double dt = (m_thermo->maxTemp() - m_thermo->minTemp())/(np-1);
    vector<double> tlog(np);
    vector<double> w(np), w2(np);

    // generate array of log(t) values
    for (size_t n = 0; n < np; n++) {
        double t = m_thermo->minTemp() + dt*n;
        tlog[n] = log(t);
    }

    // vector of polynomial coefficients
    vector<double> c(degree + 1), c2(degree + 1);
    double err, relerr, mxerr = 0.0, mxrelerr = 0.0;

    vector<double> diff(np + 1);
    m_diffcoeffs.clear();
    for (size_t k = 0; k < m_nsp; k++) {
        for (size_t j = k; j < m_nsp; j++) {
            for (size_t n = 0; n < np; n++) {
                double t = m_thermo->minTemp() + dt*n;
                double eps = m_epsilon(j,k);
                double tstar = Boltzmann * t/eps;
                double sigma = m_diam(j,k);
                double om11 = integrals.omega11(tstar, m_delta(j,k));
                double diffcoeff = 3.0/16.0 * sqrt(2.0 * Pi/m_reducedMass(k,j))
                    * pow(Boltzmann * t, 1.5) / (Pi * sigma * sigma * om11);

                // 2nd order correction
                // NOTE: THIS CORRECTION IS NOT APPLIED
                double fkj, fjk;
                getBinDiffCorrection(t, integrals, k, j, 1.0, 1.0, fkj, fjk);

                if (m_mode == CK_Mode) {
                    diff[n] = log(diffcoeff);
                    w[n] = -1.0;
                } else {
                    diff[n] = diffcoeff/pow(t, 1.5);
                    w[n] = 1.0/(diff[n]*diff[n]);
                }
            }
            polyfit(degree, tlog, diff, w, c);

            for (size_t n = 0; n < np; n++) {
                double val, fit;
                if (m_mode == CK_Mode) {
                    val = exp(diff[n]);
                    fit = exp(poly3(tlog[n], c));
                } else {
                    double t = exp(tlog[n]);
                    double pre = pow(t, 1.5);
                    val = pre * diff[n];
                    fit = pre * poly4(tlog[n], c);
                }
                err = fit - val;
                relerr = err/val;
                mxerr = std::max(mxerr, fabs(err));
                mxrelerr = std::max(mxrelerr, fabs(relerr));
            }
            m_diffcoeffs.push_back(c);
        }
    }

    m_fittingErrors["diff-coeff-max-abs-error"] = mxerr;
    m_fittingErrors["diff-coeff-max-rel-error"] = mxrelerr;
}

void GasTransport::getBinDiffCorrection(double t, MMCollisionInt& integrals,
        size_t k, size_t j, double xk, double xj, double& fkj, double& fjk)
{
    double w1 = m_thermo->molecularWeight(k);
    double w2 = m_thermo->molecularWeight(j);
    double wsum = w1 + w2;
    double wmwp = (w1 - w2)/wsum;
    double sqw12 = sqrt(w1*w2);
    double sig1 = m_sigma[k];
    double sig2 = m_sigma[j];
    double sig12 = 0.5*(m_sigma[k] + m_sigma[j]);
    double sigratio = sig1*sig1/(sig2*sig2);
    double sigratio2 = sig1*sig1/(sig12*sig12);
    double sigratio3 = sig2*sig2/(sig12*sig12);
    double tstar1 = Boltzmann * t / m_eps[k];
    double tstar2 = Boltzmann * t / m_eps[j];
    double tstar12 = Boltzmann * t / sqrt(m_eps[k] * m_eps[j]);
    double om22_1 = integrals.omega22(tstar1, m_delta(k,k));
    double om22_2 = integrals.omega22(tstar2, m_delta(j,j));
    double om11_12 = integrals.omega11(tstar12, m_delta(k,j));
    double astar_12 = integrals.astar(tstar12, m_delta(k,j));
    double bstar_12 = integrals.bstar(tstar12, m_delta(k,j));
    double cstar_12 = integrals.cstar(tstar12, m_delta(k,j));

    double cnst = sigratio * sqrt(2.0*w2/wsum) * 2.0 * w1*w1/(wsum * w2);
    double p1 = cnst * om22_1 / om11_12;

    cnst = (1.0/sigratio) * sqrt(2.0*w1/wsum) * 2.0*w2*w2/(wsum*w1);
    double p2 = cnst * om22_2 / om11_12;
    double p12 = 15.0 * wmwp*wmwp + 8.0*w1*w2*astar_12/(wsum*wsum);

    cnst = (2.0/(w2*wsum))*sqrt(2.0*w2/wsum)*sigratio2;
    double q1 = cnst*((2.5 - 1.2*bstar_12)*w1*w1 + 3.0*w2*w2
               + 1.6*w1*w2*astar_12);

    cnst = (2.0/(w1*wsum))*sqrt(2.0*w1/wsum)*sigratio3;
    double q2 = cnst*((2.5 - 1.2*bstar_12)*w2*w2 + 3.0*w1*w1
               + 1.6*w1*w2*astar_12);
    double q12 = wmwp*wmwp*15.0*(2.5 - 1.2*bstar_12)
          + 4.0*w1*w2*astar_12*(11.0 - 2.4*bstar_12)/(wsum*wsum)
          +  1.6*wsum*om22_1*om22_2/(om11_12*om11_12*sqw12)
          * sigratio2 * sigratio3;

    cnst = 6.0*cstar_12 - 5.0;
    fkj = 1.0 + 0.1*cnst*cnst *
          (p1*xk*xk + p2*xj*xj + p12*xk*xj)/
          (q1*xk*xk + q2*xj*xj + q12*xk*xj);
    fjk = 1.0 + 0.1*cnst*cnst *
          (p2*xk*xk + p1*xj*xj + p12*xk*xj)/
          (q2*xk*xk + q1*xj*xj + q12*xk*xj);
}

void GasTransport::getViscosityPolynomial(size_t i, span<double> coeffs) const
{
    checkSpeciesIndex(i);
    size_t N = (m_mode == CK_Mode) ? 4 : 5;
    checkArraySize("GasTransport::getViscosityPolynomial", coeffs.size(), N);
    for (size_t k = 0; k < N; k++) {
        coeffs[k] = m_visccoeffs[i][k];
    }
}

void GasTransport::getConductivityPolynomial(size_t i, span<double> coeffs) const
{
    checkSpeciesIndex(i);
    size_t N = (m_mode == CK_Mode) ? 4 : 5;
    checkArraySize("GasTransport::getConductivityPolynomial", coeffs.size(), N);
    for (size_t k = 0; k < N; k++) {
        coeffs[k] = m_condcoeffs[i][k];
    }
}

void GasTransport::getBinDiffusivityPolynomial(size_t i, size_t j, span<double> coeffs) const
{
    checkSpeciesIndex(i);
    checkSpeciesIndex(j);
    size_t N = (m_mode == CK_Mode) ? 4 : 5;
    checkArraySize("GasTransport::getBinDiffusivityPolynomial", coeffs.size(), N);
    size_t mi = (j >= i? i : j);
    size_t mj = (j >= i? j : i);
    size_t ic = 0;
    for (size_t ii = 0; ii < mi; ii++) {
        ic += m_nsp - ii;
    }
    ic += mj - mi;

    for (size_t k = 0; k < N; k++) {
        coeffs[k] = m_diffcoeffs[ic][k];
    }
}

void GasTransport::getCollisionIntegralPolynomial(size_t i, size_t j,
                                                 span<double> astar_coeffs,
                                                 span<double> bstar_coeffs,
                                                 span<double> cstar_coeffs) const
{
    checkSpeciesIndex(i);
    checkSpeciesIndex(j);
    size_t N = (m_mode == CK_Mode) ? 7 : COLL_INT_POLY_DEGREE + 1;
    checkArraySize("GasTransport::getCollisionIntegralPolynomial[astar]",
                   astar_coeffs.size(), N);
    checkArraySize("GasTransport::getCollisionIntegralPolynomial[bstar]",
                   bstar_coeffs.size(), N);
    checkArraySize("GasTransport::getCollisionIntegralPolynomial[cstar]",
                   cstar_coeffs.size(), N);
    for (size_t k = 0; k < N; k++) {
        astar_coeffs[k] = m_astar_poly[m_poly[i][j]][k];
        bstar_coeffs[k] = m_bstar_poly[m_poly[i][j]][k];
        cstar_coeffs[k] = m_cstar_poly[m_poly[i][j]][k];
    }
}

void GasTransport::setViscosityPolynomial(size_t i, span<double> coeffs)
{
    checkSpeciesIndex(i);
    size_t N = (m_mode == CK_Mode) ? 4 : 5;
    checkArraySize("GasTransport::setViscosityPolynomial", coeffs.size(), N);
    for (size_t k = 0; k < N; k++) {
        m_visccoeffs[i][k] = coeffs[k];
    }
    invalidateCache();
}

void GasTransport::setConductivityPolynomial(size_t i, span<double> coeffs)
{
    checkSpeciesIndex(i);
    size_t N = (m_mode == CK_Mode) ? 4 : 5;
    checkArraySize("GasTransport::setConductivityPolynomial", coeffs.size(), N);
    for (size_t k = 0; k < N; k++) {
        m_condcoeffs[i][k] = coeffs[k];
    }
    invalidateCache();
}

void GasTransport::setBinDiffusivityPolynomial(size_t i, size_t j, span<double> coeffs)
{
    checkSpeciesIndex(i);
    checkSpeciesIndex(j);
    size_t N = (m_mode == CK_Mode) ? 4 : 5;
    checkArraySize("GasTransport::setBinDiffusivityPolynomial", coeffs.size(), N);
    size_t mi = (j >= i? i : j);
    size_t mj = (j >= i? j : i);
    size_t ic = 0;
    for (size_t ii = 0; ii < mi; ii++) {
        ic += m_nsp - ii;
    }
    ic += mj - mi;

    for (size_t k = 0; k < N; k++) {
        m_diffcoeffs[ic][k] = coeffs[k];
    }
    invalidateCache();
}

void GasTransport::setCollisionIntegralPolynomial(size_t i, size_t j,
    span<double> astar_coeffs, span<double> bstar_coeffs, span<double> cstar_coeffs,
    bool actualT)
{
    checkSpeciesIndex(i);
    checkSpeciesIndex(j);
    size_t N = (m_mode == CK_Mode) ? 7 : COLL_INT_POLY_DEGREE + 1;
    checkArraySize("GasTransport::setCollisionIntegralPolynomial[astar]",
                   astar_coeffs.size(), N);
    checkArraySize("GasTransport::setCollisionIntegralPolynomial[bstar]",
                   bstar_coeffs.size(), N);
    checkArraySize("GasTransport::setCollisionIntegralPolynomial[cstar]",
                   cstar_coeffs.size(), N);
    vector<double> ca(N), cb(N), cc(N);

    for (size_t k = 0; k < N; k++) {
        ca[k] = astar_coeffs[k];
        cb[k] = bstar_coeffs[k];
        cc[k] = cstar_coeffs[k];
    }

    m_astar_poly.push_back(ca);
    m_bstar_poly.push_back(cb);
    m_cstar_poly.push_back(cc);
    m_poly[j][i] = m_poly[i][j] = static_cast<int>(m_astar_poly.size()) - 1;
    m_star_poly_uses_actualT[j][i] = m_star_poly_uses_actualT[i][j] = (actualT) ? 1 : 0;
    invalidateCache();
}

}
