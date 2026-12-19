import itertools
import warnings

import numpy as np
import pytest
from pytest import approx

import cantera as ct
from .utilities import (
    compare
)


def assert_at_equilibrium(mix, abs_tol=1e-6):
    """
    Verify that ``mix`` is at chemical equilibrium by checking that the chemical
    potential of each species satisfies ``mu_k = sum_e n_{e,k} * lambda_e`` where
    ``lambda_e`` is the element potential for element e and ``n_{e,k}`` is the
    number of atoms of element e in species k. We solve for ``lambda`` by weighted
    least squares (weighting by moles so trace species do not dominate the fit),
    then require ``|mu_k - sum_e n_{e,k} lambda_e| / (R T) < abs_tol`` for every
    species whose moles are more than 1e-10 of the total. Returns the worst relative
    residual.
    """
    R = ct.gas_constant
    T = mix.T
    n_species = mix.n_species
    n_elements = mix.n_elements
    mu = np.asarray(mix.chemical_potentials)
    moles = np.asarray(mix.species_moles)
    composition = np.array([[mix.n_atoms(k, e) for e in range(n_elements)]
                            for k in range(n_species)])

    w = np.sqrt(np.maximum(moles, 0.0))
    mask = w > 0.0
    Aw = composition[mask] * w[mask, None]
    muw = mu[mask] * w[mask]
    lam, *_ = np.linalg.lstsq(Aw, muw, rcond=None)

    total = moles.sum()
    worst = 0.0
    for k in range(n_species):
        if moles[k] > 1e-10 * total:
            residual = (mu[k] - composition[k] @ lam) / (R * T)
            assert abs(residual) < abs_tol, (
                f"species {mix.species_name(k)} (k={k}): "
                f"moles={moles[k]:.3g} of total {total:.3g}, "
                f"|mu_k - sum_e n_{{e,k}} lambda_e| / RT = {abs(residual):.3g}"
            )
            worst = max(worst, abs(residual))
    return worst


class EquilTestCases:
    """
    Base class for equilibrium test cases, parameterized by the solver to use.
    """
    solver = None # must be set by subclass

    def check(self, gas, **moles):
        """
        Check that the mole fractions in `gas` match the expected values in `moles`.
        """
        nTotal = sum(moles.values())
        for name, X in moles.items():
            assert gas[name].X[0] == approx(X/nTotal)

    def test_equil_complete_stoichiometric(self):
        """
        Equilibrium should correspond to complete combustion
        """
        gas = ct.Solution("equilibrium.yaml", "complete")
        gas.TPX = 298, 100000, 'CH4:1.0, O2:2.0'
        gas.equilibrate('TP', self.solver)
        self.check(gas, CH4=0, O2=0, H2O=2, CO2=1)

    def test_equil_complete_lean(self):
        """
        Equilibrium should correspond to complete combustion (with excess O2)
        CH4 + 3 O2 -> CO2 + 2 H2O + O2
        """
        gas = ct.Solution("equilibrium.yaml", "complete")
        gas.TPX = 298, 100000, 'CH4:1.0, O2:3.0'
        gas.equilibrate('TP', self.solver)
        self.check(gas, CH4=0, O2=1, H2O=2, CO2=1)

    def test_equil_incomplete_stoichiometric(self):
        gas = ct.Solution("equilibrium.yaml", "incomplete")
        gas.TPX = 301, 100000, 'CH4:1.0, O2:2.0'
        gas.equilibrate('TP', self.solver)
        self.check(gas, CH4=0, O2=0, H2O=2, CO2=1)

    def test_equil_incomplete_lean(self):
        gas = ct.Solution("equilibrium.yaml", "incomplete")
        gas.TPX = 301, 100000, 'CH4:1.0, O2:3.0'
        gas.equilibrate('TP', self.solver)
        self.check(gas, CH4=0, O2=1, H2O=2, CO2=1)

    def test_equil_gri_stoichiometric(self):
        gas = ct.Solution('gri30.yaml', transport_model=None)
        gas.TPX = 301, 100000, 'CH4:1.0, O2:2.0'
        gas.equilibrate('TP', self.solver)
        self.check(gas, CH4=0, O2=0, H2O=2, CO2=1)

    def test_equil_gri_lean(self):
        gas = ct.Solution('gri30.yaml', transport_model=None)
        gas.TPX = 301, 100000, 'CH4:1.0, O2:3.0'
        gas.equilibrate('TP', self.solver)
        self.check(gas, CH4=0, O2=1, H2O=2, CO2=1)

    def test_equil_overconstrained1(self):
        gas = ct.Solution("equilibrium.yaml", "overconstrained-1")
        gas.TPX = 301, 100000, 'CH4:1.0, O2:1.0'
        gas.equilibrate('TP', self.solver)
        self.check(gas, CH4=1, O2=1)

    def test_equil_overconstrained2(self):
        gas = ct.Solution("equilibrium.yaml", "overconstrained-2")
        gas.TPX = 301, 100000, 'CH4:1.0, O2:1.0'
        gas.equilibrate('TP', self.solver)
        self.check(gas, CH4=1, O2=1)


class TestChemEquil(EquilTestCases):
    """
    Tests using the 'element_potential' solver.
    """

    solver = 'element_potential'

    def test_relaxed_temperature_limit(self):
        gas = ct.Solution('gri30.yaml', transport_model=None)
        gas.TPX = 299.999, 100002.0, {
            'C2H4': 0.19274682199314855,
            'N2': 0.32751737685952764,
            'O2': 0.47973580114732384,
        }
        h0 = gas.enthalpy_mass

        assert not gas.enforce_temperature_limits
        gas.enforce_temperature_limits = True
        with pytest.raises(ct.CanteraError, match="enthalpy.*temperature bounds"):
            gas.equilibrate('HP', solver='element_potential')

        gas.TPX = 299.999, 100002.0, {
            'C2H4': 0.19274682199314855,
            'N2': 0.32751737685952764,
            'O2': 0.47973580114732384,
        }
        gas.enforce_temperature_limits = False
        with pytest.warns(UserWarning, match="outside valid range"):
            gas.equilibrate('HP', solver='element_potential')
        assert gas.T > gas.max_temp
        assert gas.enthalpy_mass == approx(h0, abs=1e-3)


class TestChemEquilIllConditioned:
    """
    Tests for mixtures whose equilibrium composition is dominated by a few species,
    which leaves some element potentials determined only by species present in trace
    amounts. The Jacobian is then rank deficient to within roundoff, and the solver
    falls back to a rank-truncated step. See GitHub issue #2125.
    """

    # Combinations of mechanism, state, and composition where some element potentials
    # are not resolvable to the default tolerance, along with a tolerance loose enough
    # that they are. Each of these previously failed with "no convergence" after
    # exhausting the iteration limit, at both the default and the looser tolerance.
    ill_conditioned = [
        ("h2o2.yaml", 550, 2 * ct.one_atm, "H2O:2, N2:0.7", 1e-8),
        ("h2o2.yaml", 300, ct.one_atm, "H2O:2, N2:0.7", 1e-8),
        ("gri30.yaml", 500, ct.one_atm, "CO2:1, H2O:2, N2:7.52", 1e-7),
    ]

    # Combinations that are well conditioned enough to converge normally. These
    # exercise the unmodified LU path and must not emit a warning.
    well_conditioned = [
        ("h2o2.yaml", 1000, ct.one_atm, "H2O:2, N2:0.7"),
        ("h2o2.yaml", 2500, ct.one_atm, "H2:2, O2:1, N2:4"),
        ("gri30.yaml", 300, ct.one_atm, "CH4:1, O2:2, N2:7.52"),
    ]

    def reference(self, mech, T, P, X):
        """Equilibrium composition computed with an independent solver."""
        gas = ct.Solution(mech, transport_model=None)
        gas.TPX = T, P, X
        gas.equilibrate('TP', solver='gibbs')
        return gas.X

    @pytest.mark.parametrize("mech,T,P,X,loose_rtol", ill_conditioned)
    def test_ill_conditioned_default_rtol(self, mech, T, P, X, loose_rtol):
        # At the default tolerance the element potentials cannot be fully resolved,
        # so the solver reports the accuracy it was able to achieve.
        Xref = self.reference(mech, T, P, X)
        gas = ct.Solution(mech, transport_model=None)
        gas.TPX = T, P, X
        with pytest.warns(UserWarning, match="cannot be resolved"):
            gas.equilibrate('TP', solver='element_potential')
        assert gas.X == approx(Xref, abs=2e-7)

    @pytest.mark.parametrize("mech,T,P,X,loose_rtol", ill_conditioned)
    def test_ill_conditioned_loose_rtol(self, mech, T, P, X, loose_rtol):
        # With a tolerance the conditioning can support, the same cases converge
        # normally and without a warning.
        Xref = self.reference(mech, T, P, X)
        gas = ct.Solution(mech, transport_model=None)
        gas.TPX = T, P, X
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            gas.equilibrate('TP', solver='element_potential', rtol=loose_rtol)
        assert gas.X == approx(Xref, abs=2e-7)

    @pytest.mark.parametrize("mech,T,P,X", well_conditioned)
    def test_well_conditioned_unaffected(self, mech, T, P, X):
        # Well-conditioned problems keep using the plain LU step and converge to the
        # default tolerance without any loss of accuracy.
        Xref = self.reference(mech, T, P, X)
        gas = ct.Solution(mech, transport_model=None)
        gas.TPX = T, P, X
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            gas.equilibrate('TP', solver='element_potential')
        assert gas.X == approx(Xref, abs=1e-9)

    @pytest.mark.parametrize("mech,T,P,X,loose_rtol", ill_conditioned)
    def test_auto_prefers_accurate_solver(self, mech, T, P, X, loose_rtol):
        # The 'auto' solver should not settle for the reduced-accuracy element
        # potential result when a Gibbs minimization solver can meet the requested
        # tolerance. Since that result is discarded, there is nothing for the user
        # to act on and no warning should be emitted.
        Xref = self.reference(mech, T, P, X)
        gas = ct.Solution(mech, transport_model=None)
        gas.TPX = T, P, X
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            gas.equilibrate('TP')  # solver='auto' is the default
        assert gas.X == approx(Xref, abs=1e-12)

    def test_auto_resolves_trace_species(self):
        # Trace species are exponentially sensitive to the element potentials that
        # cannot be resolved, so they are where the element potential solver does
        # worst. Check that the default solver is not affected by this.
        mech, T, P, X, _ = self.ill_conditioned[0]
        gas = ct.Solution(mech, transport_model=None)
        gas.TPX = T, P, X
        gas.equilibrate('TP')
        # The element potential solver leaves H2 near the 1e-8 value used to
        # initialize the trace species, six orders of magnitude too high.
        assert gas['H2'].X[0] == approx(1.5e-14, rel=0.5)
        assert gas['O2'].X[0] == approx(9e-15, rel=0.5)

    def test_unconvergeable_still_fails(self):
        # A reduced-accuracy solution is only accepted where the Jacobian is
        # genuinely rank deficient and the remaining residual is small. A mixture
        # that the element potential solver simply cannot handle must still be
        # reported as a failure rather than being accepted as approximate.
        gas = ct.Solution("h2o2.yaml", transport_model=None)
        gas.TPX = 300, ct.one_atm, "H2:2, O2:1"
        with pytest.raises(ct.CanteraError,
                           match="element potential iteration failed"):
            gas.equilibrate('TP', solver='element_potential')

        # The 'auto' solver falls back and gets the right answer.
        gas.TPX = 300, ct.one_atm, "H2:2, O2:1"
        gas.equilibrate('TP')
        assert gas['H2O'].X[0] == approx(1.0)


class TestMultiphaseEquil(EquilTestCases):
    """
    Tests using the 'gibbs' solver.
    """

    solver = 'gibbs'

    def test_trace_solution_species(self):
        s = """
        phases:
        - name: gas
          thermo: ideal-gas
          species: [{nasa_gas.yaml/species: [C, CO, CO2, C2]}]
          skip-undeclared-elements: true
          elements: [C, O]
        """
        gas = ct.Solution(yaml=s)
        gas.TPX = 300, 1e5, 'CO2:1'
        gas.equilibrate('TP', self.solver, max_steps=10000)
        assert gas['CO2'].X[0] == approx(1.0)

    def test_equil_gri_stoichiometric(self):
        gas = ct.Solution('gri30.yaml', transport_model=None)
        gas.TPX = 301, 100000, 'CH4:1.0, O2:2.0'
        gas.equilibrate('TP', self.solver)
        self.check(gas, CH4=0, O2=0, H2O=2, CO2=1)

    def test_equil_gri_lean(self):
        gas = ct.Solution('gri30.yaml', transport_model=None)
        gas.TPX = 301, 100000, 'CH4:1.0, O2:3.0'
        gas.equilibrate('TP', self.solver)
        self.check(gas, CH4=0, O2=1, H2O=2, CO2=1)


class TestMultiphase_H2O2_TwoPhase:
    """
    Stress test for the 'gibbs' (``MultiPhaseEquil``) solver on a two-phase setup where
    the second phase is a subset of the h2o2 mechanism species and the mixture
    composition is stoichiometric with respect to H2 and O2. Verifies element
    conservation and that the converged state satisfies the element-potential
    consistency condition, sampling a range of phase2 compositions, temperatures,
    pressures, and inert moles. Regression coverage for the cluster of MultiPhaseEquil
    fixes addressing issue #1023.
    """

    # Spot-check conditions chosen to exercise the regimes that previously had failures
    # (issue #1023): low T where the answer is fully-combusted, mid T where minor
    # species start to matter, high T where dissociation becomes significant, and a
    # high-T/high-P combination.
    _H2O2_TPN = [
        (400, 1.0, 0.1),
        (500, 2.0, 0.3),
        (1000, 5.0, 0.7),
        (1300, 5.0, 0.7),
        (1700, 1.0, 0.0),
        (2000, 20.0, 0.7),
    ]

    @staticmethod
    def _h2o2_phase2_samples(n=20):
        """Deterministic sample of ~n phase2 species combinations from h2o2.yaml,
        spanning all combination sizes from 2 to the full set."""
        species = ['H2', 'H', 'O', 'O2', 'OH', 'H2O', 'HO2', 'H2O2', 'AR', 'N2']
        combos = [c for r in range(2, len(species) + 1)
                    for c in itertools.combinations(species, r)]
        stride = max(1, len(combos) // n)
        return [list(c) for c in combos[::stride][:n]]

    @pytest.mark.parametrize("phase2_names", _h2o2_phase2_samples())
    @pytest.mark.parametrize("T,P_atm,N_inert", _H2O2_TPN)
    def test_equilibrate(self, T, P_atm, N_inert, phase2_names):
        S = ct.Species.list_from_file('h2o2.yaml')
        phase1 = ct.Solution('h2o2.yaml')
        phase2 = ct.Solution(thermo='ideal-gas',
                             species=[s for s in S if s.name in phase2_names])

        P = P_atm * ct.one_atm
        initial = {"O2": 1.0, "H2": 2.0, "N2": N_inert}
        phase1.TPX = T, P, initial
        mix = ct.Mixture([(phase1, sum(initial.values())), (phase2, 0.0)])
        elements_before = np.array([mix.element_moles(e)
                                    for e in range(mix.n_elements)])

        mix.T = T
        mix.P = P
        # The default max_steps=1000 is not enough for a handful of corner cases (e.g.
        # T=1700, N_inert=0 with phase2 = {H2, O, O2, OH, H2O, N2}) where atom transfer
        # to phase2 is constrained by a single very-small species.
        mix.equilibrate('TP', solver='gibbs', max_steps=5000)

        elements_after = np.array([mix.element_moles(e)
                                   for e in range(mix.n_elements)])
        np.testing.assert_allclose(elements_after, elements_before, rtol=1e-7,
                                   atol=1e-12,
                                   err_msg="element moles changed during equilibration")
        assert_at_equilibrium(mix, abs_tol=1e-6)


class TestMultiphase_CHO:
    """
    Regression tests for the 'gibbs' (``MultiPhaseEquil``) solver on C/H/O compositions
    which previously failed to converge (Issue #265). Each case uses the GRI 3.0 gas
    phase at 923 K and 1 atm, with the element amounts set by integer atom counts (C, H,
    O). The cases exercise the two failure mechanisms that were fixed:

    - A trace single-species condensed phase (graphite) pinning the step size to a
      negligible value (oxygen-rich cases such as C=23, H=79, O=98).
    - A depleted species left in the component basis, which throttles every reaction
      that must consume it and sends the solver into a non-converging limit cycle
      (carbon-rich, low-oxygen cases such as C=77, H=120, O=3).
    """

    T = 923.0
    P = ct.one_atm

    @staticmethod
    def _ids(cases):
        return [f"C{C}-H{H}-O{O}" for C, H, O in cases]

    def _check(self, phases, C, H, O, max_steps):
        gas = phases[0][0]
        gas.TPX = self.T, self.P, {'C': C, 'H': H, 'O': O}
        mix = ct.Mixture(phases)
        elements_before = np.array([mix.element_moles(e)
                                    for e in range(mix.n_elements)])
        mix.T = self.T
        mix.P = self.P
        mix.equilibrate('TP', solver='gibbs', max_steps=max_steps)
        elements_after = np.array([mix.element_moles(e)
                                   for e in range(mix.n_elements)])
        np.testing.assert_allclose(
            elements_after, elements_before, rtol=1e-7, atol=1e-12,
            err_msg="element moles changed during equilibration")
        assert_at_equilibrium(mix, abs_tol=1e-6)

    # (C, H, O) atom counts. Single-phase (gas only) cases are carbon-rich, low-oxygen
    # compositions that previously stalled in a component-basis limit cycle.
    _single_phase = [
        (40, 147, 13), (77, 120, 3), (78, 119, 4),
        (80, 117, 3), (77, 119, 4), (80, 116, 4),
    ]
    @pytest.mark.parametrize("C,H,O", _single_phase, ids=_ids(_single_phase))
    def test_single_phase(self, C, H, O):
        gas = ct.Solution('gri30.yaml', transport_model=None)
        self._check([(gas, 1.0)], C, H, O, max_steps=2000)

    # Two-phase (gas + graphite) cases: oxygen-rich (trace condensed-phase pinning)
    # through carbon-rich (slow convergence with the condensed phase present).
    _two_phase = [
        (23, 79, 98), (124, 67, 9), (160, 36, 4),
        (150, 46, 4), (100, 90, 10), (40, 147, 13),
    ]
    @pytest.mark.parametrize("C,H,O", _two_phase, ids=_ids(_two_phase))
    def test_two_phase(self, C, H, O):
        gas = ct.Solution('gri30.yaml', transport_model=None)
        carbon = ct.Solution('graphite.yaml')
        self._check([(gas, 1.0), (carbon, 0.0)], C, H, O, max_steps=5000)


class TestMultiphase_VCS_CHO:
    """
    Regression tests for the 'vcs' (``vcs_MultiPhaseEquil``) solver on C/H/O
    compositions which previously failed to converge (Issue #266). Each case uses
    the GRI 3.0 gas phase plus a graphite condensed phase at 923 K and 1 atm, with
    the element amounts set by integer atom counts (C, H, O).
    """

    T = 923.0
    P = ct.one_atm

    @staticmethod
    def _ids(cases):
        return [f"C{C}-H{H}-O{O}" for C, H, O in cases]

    def _check(self, C, H, O, max_steps):
        gas = ct.Solution('gri30.yaml', transport_model=None)
        carbon = ct.Solution('graphite.yaml')
        gas.TPX = self.T, self.P, {'C': C, 'H': H, 'O': O}
        mix = ct.Mixture([(gas, 1.0), (carbon, 0.0)])
        elements_before = np.array([mix.element_moles(e)
                                    for e in range(mix.n_elements)])
        mix.T = self.T
        mix.P = self.P
        mix.equilibrate('TP', solver='vcs', max_steps=max_steps)
        elements_after = np.array([mix.element_moles(e)
                                   for e in range(mix.n_elements)])
        np.testing.assert_allclose(
            elements_after, elements_before, rtol=1e-7, atol=1e-12,
            err_msg="element moles changed during equilibration")
        assert_at_equilibrium(mix, abs_tol=1e-6)

    # A representative spread across the band of compositions (C=13..30) that
    # previously triggered the basis-swap oscillation, including its edges.
    _cases = [
        (13, 78, 9), (15, 70, 15), (16, 65, 19), (20, 60, 20),
        (22, 56, 22), (25, 50, 25), (27, 44, 29), (30, 36, 34),
    ]
    @pytest.mark.parametrize("C,H,O", _cases, ids=_ids(_cases))
    def test_two_phase(self, C, H, O):
        self._check(C, H, O, max_steps=10000)


@pytest.fixture(scope='function')
def extra_elements(request):
    s = """
    phases:
    - name: gas
      thermo: ideal-gas
      elements: [H, Ar, C, O, Cl, N]
      species: [{gri30.yaml/species: [AR, N2, CH4, O2, CO2, H2O, CO, H2, OH]}]
    """
    request.cls.gas = ct.Solution(yaml=s)
    request.cls.gas.TP = 300, 101325
    request.cls.gas.set_equivalence_ratio(0.8, 'CH4', 'O2:1.0, N2:3.76')

@pytest.mark.usefixtures('extra_elements')
class TestEquilExtraElements:
    """
    Tests equilibrium with extra elements that are not involved in the reactions.
    """

    def test_auto(self):
        # Succeeds after falling back to VCS
        self.gas.equilibrate('TP')
        assert self.gas['CH4'].X[0] == approx(0.0)

    @pytest.mark.xfail
    def test_element_potential(self):
        self.gas.equilibrate('TP', solver='element_potential')
        assert self.gas['CH4'].X[0] == approx(0.0)

    def test_gibbs(self):
        self.gas.equilibrate('TP', solver='gibbs')
        assert self.gas['CH4'].X[0] == approx(0.0)

    def test_vcs(self):
        self.gas.equilibrate('TP', solver='vcs')
        assert self.gas['CH4'].X[0] == approx(0.0)


class TestVCS_EquilTest(EquilTestCases):
    """
    Tests using the 'vcs' solver.
    """

    solver = 'vcs'


@pytest.fixture(scope='function')
def koh_equil(request):
    phase_names = ['K_solid', 'K_liquid', 'KOH_a', 'KOH_b', 'KOH_liquid', 'K2O2_solid',
                'K2O_solid', 'KO2_solid', 'ice', 'liquid_water', 'KOH_plasma']
    phases = [ct.Solution('KOH.yaml', name) for name in phase_names]
    request.cls.mix = ct.Mixture(phases)

@pytest.mark.usefixtures('koh_equil')
class TestKOH_Equil:
    """
    Test roughly based on examples/multiphase/plasma_equilibrium.py
    """

    def test_equil_TP(self, test_data_path):
        temperatures = range(350, 5000, 300)
        data = np.zeros((len(temperatures), self.mix.n_species+1))
        data[:,0] = temperatures

        for i,T in enumerate(temperatures):
            self.mix.T = T
            self.mix.P = ct.one_atm
            self.mix.species_moles = 'K:1.03, H2:2.12, O2:0.9'
            self.mix.equilibrate('TP', solver='vcs')

            data[i,1:] = self.mix.species_moles

        # The reference values for this test are all completely non-physical, due to the
        # VCS solver extrapolating thermo polynomials outside of their valid range. See
        # https://github.com/Cantera/cantera/issues/270. The results show ice at
        # temperatures of over 1000 K, and liquid water for temperatures of 2000-5000 K.
        compare(data, test_data_path / "koh-equil-TP.csv")

    @pytest.mark.slow_test
    def test_equil_HP(self, test_data_path):
        temperatures = range(350, 5000, 300)
        data = np.zeros((len(temperatures), self.mix.n_species+2))
        data[:,0] = temperatures

        # The outer iteration for the temperature *should* be able to
        # converge from further away, but in practice, it can't. (Of course,
        # changing this value requires replacing the reference output)
        dT = 1
        self.mix.P = ct.one_atm

        for i,T in enumerate(temperatures):
            self.mix.species_moles = 'K:1.03, H2:2.12, O2:0.9'
            self.mix.T = T - dT
            self.mix.equilibrate('TP', solver='vcs')
            self.mix.T = T
            self.mix.equilibrate('HP', solver='vcs')

            data[i,1] = self.mix.T # equilibrated temperature
            data[i,2:] = self.mix.species_moles

        compare(data, test_data_path / "koh-equil-HP.csv")


@pytest.fixture(scope='function')
def carbon_equil(request):
    request.cls.gas = ct.Solution('gri30.yaml', transport_model=None)
    request.cls.carbon = ct.Solution("graphite.yaml")
    request.cls.fuel = 'CH4'
    request.cls.mix_phases = [(request.cls.gas, 1.0), (request.cls.carbon, 0.0)]
    request.cls.n_species = request.cls.gas.n_species + request.cls.carbon.n_species

@pytest.mark.usefixtures('carbon_equil')
class TestEquil_GasCarbon:
    "Test roughly based on examples/multiphase/adiabatic.py"

    @pytest.fixture(autouse=True)
    def inject_fixtures(self, test_data_path):
        self.test_data_path = test_data_path

    @pytest.mark.parametrize("solver,P,ref_file,estimate_equil", [
        ('gibbs', ct.one_atm, "gas-carbon-equil.csv", 0),
        ('vcs', ct.one_atm, "gas-carbon-equil.csv", 0),
        ('vcs', ct.one_atm, "gas-carbon-equil.csv", -1),
        ('gibbs', 5 * ct.one_atm, "gas-carbon-equil-5atm.csv", 0),
        ('vcs', 5 * ct.one_atm, "gas-carbon-equil-5atm.csv", 0),
    ])
    def test_equilibrate(self, solver, P, ref_file, estimate_equil):
        n_points = 12
        T = 300
        data = np.zeros((n_points, 2+self.n_species))
        phi = np.linspace(0.3, 3.5, n_points)
        for i in range(n_points):
            self.gas.set_equivalence_ratio(phi[i], self.fuel,
                                           {'O2': 1.0, 'N2': 3.76})
            mix = ct.Mixture(self.mix_phases)
            mix.T = T
            mix.P = P

            # equilibrate the mixture adiabatically at constant P
            mix.equilibrate('HP', solver=solver, max_steps=1000,
                            estimate_equil=estimate_equil)
            data[i,:2] = (phi[i], mix.T)
            data[i,2:] = mix.species_moles

        compare(data, self.test_data_path / ref_file, rtol=1e-7)


class Test_IdealSolidSolnPhase_Equil:
    def test_equil(self):
        gas = ct.ThermoPhase("IdealSolidSolnPhaseExample.yaml")
        gas.TPX = 500, ct.one_atm, 'C2H2-graph: 1.0'

        gas.equilibrate('TP', solver='element_potential')
        assert gas['C-graph'].X[0] == approx(2.0 / 3.0)
        assert gas['H2-solute'].X[0] == approx(1.0 / 3.0)


class TestMultiphase_VaporLiquidHydrocarbon:
    """
    Regression test for element conservation in a two-phase vapor/liquid hydrocarbon
    mixture (C8H18, C6H6, C7H8). Previously, elements were not conserved after
    equilibration due to errors in MultiPhaseEquil with "trace" species.
    Regression coverage for issue #425.
    """

    _gas_yaml = """
    phases:
    - name: vapor
      thermo: ideal-gas
      elements: [O, H, C]
      species: [{nasa_gas.yaml/species: ["C8H18,n-octane", C6H6, C7H8]}]
      state: {T: 300.0, P: 1 atm}
    """

    _liquid_yaml = """
    phases:
    - name: liquid
      elements: [O, H, C]
      thermo: ideal-condensed
      species: ["C8H18(L),n-octa", C6H6(L), C7H8(L)]
      state: {T: 300.0, P: 1 atm}

    # Species data from nasa_condensed.yaml, augmented with (fake) density data
    species:
    - name: C8H18(L),n-octa
      composition: {C: 8, H: 18}
      thermo:
        model: NASA7
        temperature-ranges: [220.0, 300.0]
        data:
        - [71.413393, -0.5020795, 1.834199e-03, -2.0450165e-06, 0.0, -4.1243725e+04,
          -277.2224]
      equation-of-state:
        model: constant-volume
        density: 0.8765 g/cm^3
    - name: C6H6(L)
      composition: {C: 6, H: 6}
      thermo:
        model: NASA7
        temperature-ranges: [278.68, 500.0]
        data:
        - [63.6690229, -0.600534398, 2.6679281e-03, -5.06308828e-06, 3.63955562e-09,
          -1670.85472, -243.891797]
      equation-of-state:
        model: constant-volume
        density: 0.8765 g/cm^3
    - name: C7H8(L)
      composition: {C: 7, H: 8}
      thermo:
        model: NASA7
        temperature-ranges: [178.15, 500.0]
        data:
        - [29.3676022, -0.194722686, 9.74773096e-04, -1.91472689e-06, 1.48097019e-09,
          -4163.18442, -112.019966]
      equation-of-state:
        model: constant-volume
        density: 0.8765 g/cm^3
    """

    @pytest.mark.parametrize("n_C7H8_vapor", [1, 2, 3, 5, 9, 11, 20])
    def test_element_conservation(self, n_C7H8_vapor):
        liquid = ct.Solution(yaml=self._liquid_yaml)
        vapor = ct.Solution(yaml=self._gas_yaml)

        liquid.Y = {'C7H8(L)': 1.0, 'C6H6(L)': 1.0}
        vapor.Y = {'C7H8': n_C7H8_vapor, 'C6H6': 1.0}
        mix = ct.Mixture([(vapor, 1.0), (liquid, 1.0)])

        mix.T = 373.15
        mix.P = 101325.0
        elements_before = [mix.element_moles(e) for e in range(mix.n_elements)]
        mix.equilibrate('TP', solver='gibbs', max_steps=5000)
        elements_after = [mix.element_moles(e) for e in range(mix.n_elements)]

        assert elements_after == approx(elements_before, rel=1e-7)


@pytest.mark.parametrize("solver,include_h2o",
                         [("gibbs", False), ("vcs", False),
                          ("gibbs", True), ("vcs", True)])
def test_excluded_species_extra_element(solver, include_h2o):
    """
    Test equilibration of a Pb/O/C mixture where one of the condensed phases (PbO(yw))
    has thermo data only valid above 762 K. When equilibrating at 400 K, the solver
    should exclude PbO(yw) and redistribute its elemental contribution to valid species,
    regardless of whether PbO(yw) appears in the initial composition.

    Also test a case when a mixture includes a phase (H2O_s) that introduces an
    element (H) with zero abundance and only one phase containing that element.

    Adapted from issue report https://github.com/Cantera/cantera/issues/160.
    """
    _pb_phases_yaml_with_H2O = """
    phases:
    - name: gas
      thermo: ideal-gas
      species: [{nasa_gas.yaml/species: [Pb, O, C]}]
    - name: H2O_s
      thermo: fixed-stoichiometry
      species: [{nasa_condensed.yaml/species: [H2O(s)]}]
    - name: C_gr
      thermo: fixed-stoichiometry
      species: [{nasa_condensed.yaml/species: [C(gr)]}]
    - name: Pb_s
      thermo: fixed-stoichiometry
      species: [{nasa_condensed.yaml/species: [Pb(cr)]}]
    - name: PbO_rd
      thermo: fixed-stoichiometry
      species: [{nasa_condensed.yaml/species: [PbO(rd)]}]
    - name: PbO_yw
      thermo: fixed-stoichiometry
      species: [{nasa_condensed.yaml/species: [PbO(yw)]}]
    - name: PbO2_s
      thermo: fixed-stoichiometry
      species: [{nasa_condensed.yaml/species: [PbO2(s)]}]
    - name: Pb3O4_s
      thermo: fixed-stoichiometry
      species: [{nasa_condensed.yaml/species: [Pb3O4(s)]}]
    """
    if include_h2o:
        phase_names = ['gas', 'H2O_s', 'C_gr', 'Pb_s', 'PbO_rd', 'PbO_yw', 'PbO2_s',
                       'Pb3O4_s']
    else:
        phase_names = ['gas', 'C_gr', 'Pb_s', 'PbO_rd', 'PbO_yw', 'PbO2_s', 'Pb3O4_s']
    phases = [ct.Solution(yaml=_pb_phases_yaml_with_H2O, name=n) for n in phase_names]
    mix = ct.Mixture(phases)
    mix.T = 400
    mix.P = ct.one_atm
    mix.species_moles = 'O:3, Pb:1, C:1'
    mix.equilibrate('TP', solver='gibbs', rtol=1e-10)
    phase_moles_ref = mix.phase_moles()

    # Initial composition includes PbO(yw), which has no valid thermo at 400 K and is
    # excluded from the calculation. The solver should redistribute its Pb and O atoms
    # to valid species and converge to the same equilibrium as when initialized with
    # elemental species (mix1).
    mix.T = 400
    mix.P = ct.one_atm
    mix.species_moles = 'O:2, PbO(yw):1, C:1'  # same element totals
    mix.equilibrate('TP', solver=solver, rtol=1e-10, max_steps=10000, max_iter=10000)

    # PbO2(s) and C(gr) should be present; PbO(yw) excluded and absent; H2O(s) absent
    if include_h2o:
        assert mix.phase_moles("H2O_s") == approx(0.0)
    assert mix.phase_moles("PbO_yw") == approx(0.0)
    assert mix.phase_moles("PbO2_s") == approx(1.0, rel=1e-6)
    assert mix.phase_moles() == approx(phase_moles_ref, rel=1e-6)


def _methane_air_water_mixture(T):
    """
    Stoichiometric methane/air mixture with excess liquid water as a heat sink, at
    temperature ``T`` and 1 atm. Used by the excluded-species regression tests below.
    """
    liquid = ct.Solution('water.yaml', 'liquid_water')
    gas = ct.Solution('gri30.yaml', transport_model=None)
    gas.TPX = 300, ct.one_atm, 'O2:1.0, N2:3.76, CH4:0.5'
    mix = ct.Mixture([(gas, 1.0), (liquid, 2.0)])
    mix.T = T
    mix.P = ct.one_atm
    return mix


@pytest.mark.parametrize("solver", ["vcs", "gibbs"])
def test_excluded_species_HP(solver):
    """
    Constant enthalpy/pressure equilibration of a methane/air mixture with excess liquid
    water acting as a heat sink. The temperature search visits temperatures where liquid
    water's thermo data are invalid; the solver must exclude liquid water at those
    temperatures while redistributing its (multi-element) elemental content to the
    polyatomic component species without corrupting the element abundances. Regression
    test for https://github.com/Cantera/cantera/issues/268.
    """
    mix = _methane_air_water_mixture(300)
    elements = ['H', 'O', 'C', 'N']
    elements_before = [mix.element_moles(e) for e in elements]

    mix.equilibrate('HP', solver=solver)

    # Element abundances must be conserved through the temperature search
    assert [mix.element_moles(e) for e in elements] == approx(elements_before, rel=1e-7)
    assert_at_equilibrium(mix)


@pytest.mark.parametrize("solver", ["vcs", "gibbs"])
def test_excluded_species_TP_polyatomic(solver):
    """
    Constant temperature/pressure equilibration at a temperature where liquid water's
    thermo data are invalid, but with liquid water present in the initial composition.
    The solver excludes liquid water and must redistribute its multi-element (H, O)
    content onto the *polyatomic* gas-phase component species. This is the narrowest
    direct reproducer of the redistribution bug: when the component formula matrix is not
    the identity (i.e. components are not monatomic), adding the missing element totals
    directly to the component moles corrupts the element abundances. Regression test for
    the redistribution introduced in https://github.com/Cantera/cantera/pull/2116.
    """
    mix = _methane_air_water_mixture(1000.0)  # liquid water is excluded at this T
    elements = ['H', 'O', 'C', 'N']
    elements_before = [mix.element_moles(e) for e in elements]

    mix.equilibrate('TP', solver=solver)

    # Element abundances must be conserved despite the excluded liquid water
    assert [mix.element_moles(e) for e in elements] == approx(elements_before, rel=1e-7)
    assert_at_equilibrium(mix)


class TestSurfaceMultiphaseEquil:
    """VCS equilibrium conserves the sites of each ideal surface (#1720)."""

    @staticmethod
    def make_phases(sizes=(1, 1), preference=4, charge=0, single=False,
                    surface_X=None):
        charged_composition = f", E: {-charge}" if charge else ""
        surface_species = "As" if single else "As, Bs"
        definition = f"""
        phases:
        - name: gas
          thermo: ideal-gas
          species: [A, B]
        - name: surface
          thermo: ideal-surface
          species: [{surface_species}]
          site-density: 1
          kinetics: surface
          reactions: none
        species:
        - name: A
          composition: {{H: 1}}
          thermo: {{model: constant-cp}}
        - name: B
          composition: {{He: 1}}
          thermo: {{model: constant-cp}}
        - name: As
          composition: {{H: 1{charged_composition}}}
          sites: {sizes[0]}
          thermo:
            model: constant-cp
            s0: {ct.gas_constant * np.log(preference)}
        - name: Bs
          composition: {{He: 1}}
          sites: {sizes[1]}
          thermo: {{model: constant-cp}}
        """
        gas = ct.Solution(yaml=definition, name="gas", transport_model="none")
        surf = ct.Interface(yaml=definition, name="surface")
        surf.site_density = 1
        gas.TPX = 1000, ct.one_atm, [0.8, 0.2]
        if surface_X is None:
            surface_X = [1] if single else [0.2, 0.8]
        surf.TPX = gas.TP + (surface_X,)
        return gas, surf

    @staticmethod
    def constraints(mix):
        # Construct chemical and site balances directly from the phase metadata.
        # The public mixture element list must contain only chemical elements.
        phases = [mix.phase(i) for i in range(mix.n_phases)]
        elements = list(dict.fromkeys(e for p in phases for e in p.element_names))
        surfaces = [i for i, p in enumerate(phases)
                    if p.thermo_model == "ideal-surface"]
        assert mix.n_elements == len(elements)
        matrix = np.zeros((len(elements) + len(surfaces), mix.n_species))
        offset = 0
        for i, phase in enumerate(phases):
            for k in range(phase.n_species):
                for e in phase.element_names:
                    matrix[elements.index(e), offset + k] = phase.n_atoms(k, e)
                if i in surfaces:
                    matrix[len(elements) + surfaces.index(i), offset + k] = (
                        phase.species(k).size)
            offset += phase.n_species
        return matrix

    @staticmethod
    def gibbs(mix):
        return np.dot(mix.species_moles, mix.chemical_potentials)

    def check_equilibrium(self, mix, matrix, initial, initial_gibbs):
        final = mix.species_moles.copy()
        assert np.all(np.isfinite(final))
        assert np.all(final >= 0)
        assert matrix @ final == approx(matrix @ initial, rel=1e-9, abs=1e-13)

        # Include one independent site potential per surface in the KKT equations.
        present = final > 1e-12 * final.sum()
        mu_RT = mix.chemical_potentials / (ct.gas_constant * mix.T)
        potentials, *_ = np.linalg.lstsq(matrix[:, present].T, mu_RT[present],
                                         rcond=None)
        assert matrix[:, present].T @ potentials == approx(mu_RT[present], abs=2e-6)
        equilibrium_gibbs = self.gibbs(mix)
        assert equilibrium_gibbs <= initial_gibbs + 1e-8 * ct.gas_constant * mix.T

        # Convex combinations with the initial state preserve every balance and
        # provide feasible competitors without using the equilibrium solver.
        try:
            for fraction in (0.01, 0.5):
                mix.species_moles = (1 - fraction) * final + fraction * initial
                assert matrix @ mix.species_moles == approx(
                    matrix @ initial, rel=1e-9, abs=1e-13)
                assert self.gibbs(mix) >= (equilibrium_gibbs
                                           - 1e-8 * ct.gas_constant * mix.T)
        finally:
            mix.species_moles = final

    def equilibrate(self, mix, solver):
        matrix = self.constraints(mix)
        initial = mix.species_moles.copy()
        initial_gibbs = self.gibbs(mix)
        temperature, pressure = mix.T, mix.P
        mix.equilibrate("TP", solver=solver, rtol=1e-10, max_steps=2000)
        assert mix.T == temperature
        assert mix.P == pressure
        self.check_equilibrium(mix, matrix, initial, initial_gibbs)

    @pytest.mark.parametrize("solver", ["vcs", "auto"])
    @pytest.mark.parametrize("size", [1, 2])
    @pytest.mark.parametrize("surface_first", [False, True])
    def test_analytic_equilibrium(self, solver, size, surface_first):
        gas, surf = self.make_phases(sizes=(size, size))
        phases = [(gas, 1), (surf, 1)]
        mix = ct.Mixture(phases[::-1] if surface_first else phases)
        initial_gibbs = self.gibbs(mix)
        self.equilibrate(mix, solver)
        # mu_As^0 / RT = -log(4). With one H and one He atom in total,
        # X_As / X_Bs = 4 X_A / X_B gives X_As=2/3 and X_A=1/3.
        assert gas.X == approx([1/3, 2/3], abs=1e-8)
        assert surf.coverages == approx([2/3, 1/3], abs=1e-8)
        assert mix.phase_moles(surf) == approx(1, abs=1e-10)
        assert size * mix.phase_moles(surf) == approx(size, abs=1e-10)
        assert surf.activity_coefficients == approx([1, 1])
        assert self.gibbs(mix) < initial_gibbs - 0.01 * ct.gas_constant * mix.T

    @pytest.mark.parametrize("solver", ["vcs", "auto"])
    def test_independent_surfaces_with_same_name(self, solver):
        gas, surf1 = self.make_phases()
        _, surf2 = self.make_phases(sizes=(2, 2), preference=16)
        surf2.X = [0.7, 0.3]
        assert surf1.name == surf2.name
        mix = ct.Mixture([(surf1, 1), (gas, 1), (surf2, 0.5)])
        self.equilibrate(mix, solver)
        # Use phase indices: name-based lookup cannot distinguish these phases.
        assert mix.phase_moles(0) == approx(1, abs=1e-10)
        assert 2 * mix.phase_moles(2) == approx(1, abs=1e-10)

    @pytest.mark.parametrize("solver", ["vcs", "auto"])
    def test_site_name_collides_with_later_chemical_element(self, solver):
        gas, surf = self.make_phases()
        later = ct.Solution(yaml="""
        elements:
        - symbol: surface_sites_0
          atomic-weight: 10
        phases:
        - name: later
          thermo: ideal-gas
          elements: [surface_sites_0]
          species: [inert]
        species:
        - name: inert
          composition: {surface_sites_0: 1}
          thermo: {model: constant-cp}
        """)
        later.TP = gas.TP
        mix = ct.Mixture([(surf, 1), (gas, 1), (later, 0.3)])
        self.equilibrate(mix, solver)
        assert mix.element_moles("surface_sites_0") == approx(0.3, abs=1e-10)
        assert mix.phase_moles(0) == approx(1, abs=1e-10)
        assert gas.X == approx([1/3, 2/3], abs=1e-8)
        assert surf.X == approx([2/3, 1/3], abs=1e-8)

    @pytest.mark.parametrize("solver", ["vcs", "auto"])
    @pytest.mark.parametrize("amount,single", [(0, False), (1, True)])
    def test_zero_capacity_and_single_species(self, solver, amount, single):
        gas, surf = self.make_phases(single=single)
        mix = ct.Mixture([(gas, 1), (surf, amount)])
        self.equilibrate(mix, solver)
        assert mix.phase_moles(surf) == approx(amount, abs=1e-12)
        assert gas.X == approx([0.8, 0.2], abs=1e-10)

    @pytest.mark.parametrize("size", [1, 2])
    @pytest.mark.parametrize("n_species", [1, 2])
    @pytest.mark.parametrize("composition", [pytest.param({}, id="empty-elements"),
                                            pytest.param({"C": 0}, id="zero-carbon")])
    def test_surface_with_only_vacancy_states(self, size, n_species, composition):
        species = []
        for k in range(n_species):
            sp = ct.Species(f"vacancy{k}", composition, size=size)
            entropy = ct.gas_constant * np.log(4) if k == 0 else 0
            sp.thermo = ct.ConstantCp(200, 3000, ct.one_atm, (300, 0, entropy, 0))
            species.append(sp)
        surf = ct.Interface(thermo="ideal-surface", species=species,
                            kinetics="surface", reactions=[])
        surf.site_density = 1
        surf.TPX = 1000, ct.one_atm, [1] if n_species == 1 else [0.2, 0.8]
        mix = ct.Mixture([(surf, 1)])
        self.equilibrate(mix, "vcs")
        expected = [1] if n_species == 1 else [0.8, 0.2]
        assert mix.species_moles == approx(expected, abs=1e-8)
        assert mix.phase_moles(0) == approx(1, abs=1e-10)
        if composition:
            assert mix.element_moles("C") == 0
        else:
            assert mix.n_elements == 0

    @pytest.mark.parametrize("T,P,sites,gas_moles,diamond_moles,theta_HH", [
        (1200, 101325, 1e-5, 0.37346440232793876, 0.973904706601698,
         0.997442000328515),
        (800, 101325, 1e-5, 0.24752046360251584, 0.8479608756049983,
         0.9999982512276374),
        (1600, 101325, 1e-5, 0.3972783906183318, 0.9977038880187284,
         0.8714736510630471),
        (1200, 2666.4473684210525, 1e-5, 0.40263099575282046, 1.0030710782644412,
         0.9854446914600354),
        (1200, 101325, 1e-3, 0.37341973611003765, 0.973908233546205,
         0.997442000328515),
    ])
    def test_diamond(self, T, P, sites, gas_moles, diamond_moles, theta_HH):
        # Frozen results from an independent constrained Gibbs calculation using
        # diamond.yaml and gri30.yaml thermochemistry, including the site balance.
        surf = ct.Interface("diamond.yaml", "diamond_100")
        diamond = surf.adjacent["diamond"]
        gas = surf.adjacent["gas"]
        mix = ct.Mixture([(surf, sites), (diamond, 1), (gas, 0.4)])
        mix.T, mix.P = T, P
        self.equilibrate(mix, "vcs")
        assert mix.phase_moles(0) == approx(sites, rel=1e-9)
        assert mix.phase_moles(1) == approx(diamond_moles, rel=2e-7)
        assert mix.phase_moles(2) == approx(gas_moles, rel=2e-7)
        assert surf.coverages[surf.species_index("c6HH")] == approx(theta_HH, rel=2e-7)

    @staticmethod
    def check_rejected(mix, pair, solver, message, **kwargs):
        initial_moles = mix.species_moles.copy()
        initial_amounts = mix.phase_moles()
        initial_TP = mix.T, mix.P
        phases = [mix.phase(i) for i in range(mix.n_phases)]
        states = [(p.state.copy(), p.P, p.electric_potential) for p in phases]
        with pytest.raises(ct.CanteraError, match=message):
            mix.equilibrate(pair, solver=solver, **kwargs)
        assert (mix.T, mix.P) == initial_TP
        assert mix.species_moles == approx(initial_moles, abs=1e-14)
        assert mix.phase_moles() == approx(initial_amounts, abs=1e-14)
        for phase, (state, pressure, potential) in zip(phases, states):
            np.testing.assert_allclose(phase.state, state, rtol=1e-14, atol=1e-14,
                                       equal_nan=True)
            assert phase.P == approx(pressure, rel=1e-14)
            assert phase.electric_potential == potential

    @pytest.mark.parametrize("pair", ["HP", "SP"])
    @pytest.mark.parametrize("surface_only", [False, True])
    @pytest.mark.parametrize("T_target,pressure", [(600, 90000), (800, 140000)])
    @pytest.mark.parametrize("y0", [0.2, 0.85])
    @pytest.mark.parametrize("solver", ["vcs", "auto"])
    def test_fixed_pressure_temperature_motion(self, pair, surface_only, T_target,
                                               pressure, y0, solver):
        # A/As and B/Bs have one inert atom each; the site size is one.
        # In the mixed system there is one Ar atom and one He atom in total.
        # For a surface alone both surface species carry one Ar atom.
        y_target = 2 / 3
        T_ref = 300
        h_as, cp = -7.5e6, 22000
        phase_count = 1 if surface_only else 2
        # The exchange chemical potential is g_As^0 plus one term
        # R*T*log(y/(1-y)) per phase. Choose s_As^0 to make it vanish.
        s_as = h_as / T_target + phase_count * ct.gas_constant * np.log(2)
        total_cp = phase_count * cp

        def species(name, atom, h0=0, s0=0):
            sp = ct.Species(name, {atom: 1})
            sp.thermo = ct.ConstantCp(200, 3000, ct.one_atm, (T_ref, h0, s0, cp))
            return sp

        surf = ct.Interface(thermo="ideal-surface", kinetics="surface", reactions=[],
                            species=[species("As", "Ar", h_as, s_as),
                                     species("Bs", "Ar" if surface_only else "He")])
        surf.site_density = 1

        def entropy_offset(y):
            ideal = y * np.log(y) + (1 - y) * np.log1p(-y)
            if not surface_only:
                ideal = 2 * ideal + np.log(pressure / ct.one_atm)
            return s_as * y - ct.gas_constant * ideal

        if pair == "HP":
            target = total_cp * (T_target - T_ref) + h_as * y_target
            T0 = T_ref + (target - h_as * y0) / total_cp
            prop = "enthalpy_mole"
        else:
            target = total_cp * np.log(T_target / T_ref) + entropy_offset(y_target)
            T0 = T_ref * np.exp((target - entropy_offset(y0)) / total_cp)
            prop = "entropy_mole"

        surf.TPX = T0, pressure, [y0, 1 - y0]
        phases = [(surf, 1)]
        expected = [y_target, 1 - y_target]
        if not surface_only:
            gas = ct.Solution(thermo="ideal-gas", species=[species("A", "Ar"),
                                                         species("B", "He")])
            gas.TPX = T0, pressure, [1 - y0, y0]
            phases.insert(0, (gas, 1))
            expected = [1 - y_target, y_target] + expected
        mix = ct.Mixture(phases)

        def total_property():
            return sum(mix.phase_moles(i) * getattr(mix.phase(i), prop)
                       for i in range(mix.n_phases))

        matrix = self.constraints(mix)
        before = matrix @ mix.species_moles
        assert abs(T0 - T_target) > 2
        assert total_property() == approx(target, rel=1e-12)
        mix.equilibrate(pair, solver=solver, rtol=1e-9)
        assert mix.T == approx(T_target, abs=3e-4)
        assert mix.P == approx(pressure, rel=1e-13)
        assert mix.species_moles == approx(expected, abs=3e-7)
        assert matrix @ mix.species_moles == approx(before, abs=3e-11)
        assert total_property() == approx(target, rel=3e-8)

    @pytest.mark.parametrize("pair,solver", [(pair, "gibbs") for pair in ("TP", "HP", "SP")] + [
        (pair, solver) for pair in ("TV", "HV", "UV", "SV")
        for solver in ("vcs", "auto", "gibbs")])
    @pytest.mark.parametrize("surface_only", [False, True])
    def test_unsupported_solver_or_constraints_preserve_state(self, pair, solver,
                                                             surface_only):
        gas, surf = self.make_phases()
        mix = ct.Mixture([(surf, 1)] if surface_only else [(surf, 1), (gas, 1)])
        message = ("unknown property pair HV" if pair == "HV"
                   else "Surface equilibrium is supported only")
        self.check_rejected(mix, pair, solver, message)

    @pytest.mark.parametrize("pair", ["HP", "SP"])
    def test_fixed_pressure_rejects_unequal_site_sizes(self, pair):
        gas, surf = self.make_phases(sizes=(1, 2))
        mix = ct.Mixture([(gas, 1), (surf, 1)])
        self.check_rejected(mix, pair, "vcs", "neutral species with equal positive site sizes")

    @pytest.mark.parametrize("pair", ["TP", "HP", "SP"])
    def test_failed_vcs_does_not_fall_back_to_gibbs(self, pair):
        gas, surf = self.make_phases()
        mix = ct.Mixture([(surf, 1), (gas, 1)])
        self.check_rejected(mix, pair, "auto",
                            "Surface equilibrium requires the VCS solver.*VCS error:",
                            max_steps=0)

    @pytest.mark.parametrize("kind", ["unequal", "charged", "coverage", "edge"])
    @pytest.mark.parametrize("solver", ["vcs", "auto"])
    def test_unsupported_surface_preserves_state(self, kind, solver):
        gas, surf = self.make_phases(sizes=(1, 2) if kind == "unequal" else (1, 1),
                                     charge=1 if kind == "charged" else 0)
        message = "neutral species with equal positive site sizes"
        if kind == "coverage":
            surf = ct.Interface("copt_covdepsurf_example.yaml", "covdep")
            message = "Only ideal surface phases"
        elif kind == "edge":
            surf = ct.Interface("surface-phases.yaml", "TPB")
            message = "Only ideal surface phases"
        mix = ct.Mixture([(gas, 1), (surf, 1)])
        self.check_rejected(mix, "TP", solver, message if solver == "vcs" else
                            "Surface equilibrium requires the VCS solver")

    @pytest.mark.parametrize("size", [0, -1])
    def test_invalid_site_sizes_rejected(self, size):
        gas, surf = self.make_phases(sizes=(1, size), surface_X=[0.9, 0.1])
        mix = ct.Mixture([(gas, 1), (surf, 1)])
        with pytest.raises(ct.CanteraError, match="positive site sizes"):
            mix.equilibrate("TP", solver="vcs")
