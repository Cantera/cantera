import gc
import re
import numpy as np
from pathlib import Path
import pytest
from pytest import approx
import sys
import textwrap
import weakref

import cantera as ct
from .utilities import load_yaml


class TestImplicitThirdBody:
    """Tests for three-body reactions with specified collision partner """

    @pytest.fixture(scope='class')
    def gas(self):
        return ct.Solution("gri30.yaml")

    def test_implicit_three_body(self, gas):
        # check equivalency of auto-detected and explicit specification
        yaml1 = """
            equation: H + 2 O2 <=> HO2 + O2
            rate-constant: {A: 2.08e+19, b: -1.24, Ea: 0.0}
            """
        rxn1 = ct.Reaction.from_yaml(yaml1, gas)
        assert rxn1.reaction_type == "three-body-Arrhenius"
        assert rxn1.third_body.default_efficiency == 0.
        assert rxn1.third_body.efficiencies == {"O2": 1}

        yaml2 = """
            equation: H + O2 + M <=> HO2 + M
            rate-constant: {A: 2.08e+19, b: -1.24, Ea: 0.0}
            default-efficiency: 0
            efficiencies: {O2: 1.0}
            """
        rxn2 = ct.Reaction.from_yaml(yaml2, gas)
        assert rxn1.third_body.efficiencies == rxn2.third_body.efficiencies
        assert rxn1.third_body.default_efficiency == rxn2.third_body.default_efficiency

    def test_duplicate(self):
        yaml = """
        phases:
        - name: gas
          thermo: ideal-gas
          kinetics: bulk
          {duplicate_handling}
          species: [{{gri30.yaml/species: all}}]

        reactions:
        - equation: H + O2 + H2O <=> HO2 + H2O
          rate-constant: {{A: 1.126e+19, b: -0.76, Ea: 0.0}}
        - equation: H + O2 + M <=> HO2 + M
          rate-constant: {{A: 1.126e+19, b: -0.76, Ea: 0.0}}
          default-efficiency: 0
          efficiencies: {{H2O: 1}}
        """

        # Default behavior is to warn
        with pytest.warns(UserWarning, match="Undeclared duplicate third body"):
            gas = ct.Solution(yaml=yaml.format(duplicate_handling=""))

        assert gas.n_reactions == 2
        R1, R2 = gas.reactions()
        assert R1.reaction_type == R2.reaction_type
        assert not R1.duplicate
        assert not R2.duplicate
        assert R1.reactants == R2.reactants
        assert R1.products == R2.products
        assert R1.third_body.efficiencies == R2.third_body.efficiencies
        assert R1.third_body.default_efficiency == R2.third_body.default_efficiency
        assert ('explicit-third-body-duplicates'
                not in gas.write_yaml(skip_user_defined=True))

        # Invalid flag value
        with pytest.raises(ct.CanteraError, match="Invalid flag"):
            yaml_error = yaml.format(
                duplicate_handling="explicit-third-body-duplicates: eggs")
            gas = ct.Solution(yaml=yaml_error)

        # Warning can be converted to an error:
        with pytest.raises(ct.CanteraError, match="Undeclared duplicate reactions"):
            yaml_error = yaml.format(
                duplicate_handling="explicit-third-body-duplicates: error")
            gas = ct.Solution(yaml=yaml_error)

        # Reactions can be automatically marked as duplicates
        yaml_dup = yaml.format(
            duplicate_handling="explicit-third-body-duplicates: mark-duplicate")
        gas = ct.Solution(yaml=yaml_dup)
        assert gas.reaction(0).duplicate
        assert gas.reaction(1).duplicate
        assert ('explicit-third-body-duplicates'
                not in gas.write_yaml(skip_user_defined=True))

        # The third-body efficiency for the explicit third body can be automatically
        # modified to eliminate the conflict
        yaml_dup = yaml.format(
            duplicate_handling="explicit-third-body-duplicates: modify-efficiency")
        gas = ct.Solution(yaml=yaml_dup)
        assert gas.reaction(1).third_body.efficiencies["H2O"] == 0

    def test_handling_as_error(self):
        yaml = """
        phases:
        - name: gas
          thermo: ideal-gas
          kinetics: bulk
          explicit-third-body-duplicates: error
          species: [{h2o2.yaml/species: all}]
          reactions: [{h2o2.yaml/reactions: all}]
        """
        gas = ct.Solution(yaml=yaml)
        assert ("explicit-third-body-duplicates: error"
                in gas.write_yaml(skip_user_defined=True))

    def test_short_serialization(self, gas):
        # check that serialized output is compact
        yaml = """
            equation: H + O2 + H2O <=> HO2 + H2O
            rate-constant: {A: 1.126e+19, b: -0.76, Ea: 0.0}
            """
        rxn = ct.Reaction.from_yaml(yaml, gas)
        input_data = rxn.input_data

        assert "type" not in input_data
        assert "default-efficiency" not in input_data
        assert "efficiencies" not in input_data

    def test_non_integer_stoich(self, gas):
        # check that non-integer coefficients prevent automatic conversion
        yaml = """
            equation: 2 H + 1.5 O2 <=> H2O + O2
            rate-constant: {A: 2.08e+19, b: -1.24, Ea: 0.0}
            """
        rxn = ct.Reaction.from_yaml(yaml, gas)
        assert rxn.reaction_type == "Arrhenius"

    def test_not_three_body(self, gas):
        # check that insufficient reactants prevent automatic conversion
        yaml = """
            equation: HCNO + H <=> H + HNCO  # Reaction 270
            rate-constant: {A: 2.1e+15, b: -0.69, Ea: 2850.0}
            """
        rxn = ct.Reaction.from_yaml(yaml, gas)
        assert rxn.reaction_type == "Arrhenius"

    def test_user_override(self, gas):
        # check that type specification prevents automatic conversion
        yaml = """
            equation: H + 2 O2 <=> HO2 + O2
            rate-constant: {A: 2.08e+19, b: -1.24, Ea: 0.0}
            type: elementary
            """
        rxn = ct.Reaction.from_yaml(yaml, gas)
        assert rxn.reaction_type == "Arrhenius"
        assert "type" in rxn.input_data
        assert rxn.input_data["type"] == "elementary"


class ReactionRateTests:
    """Test suite for reaction rate expressions"""

    _cls = None # reaction rate object to be tested
    _type = None # name of reaction rate
    _index = None # index of reaction in "kineticsfromscratch.yaml"
    _parts = {}
    _input = None # input parameters (dict corresponding to YAML)
    _yaml = None # yaml string specifying parameters

    @pytest.fixture(scope='class')
    def solution(self):
        return ct.Solution("kineticsfromscratch.yaml")

    @pytest.fixture(scope='function', autouse=True)
    def setup_test_data(self, solution):
        self.soln = solution
        self.soln.X = "H2:0.1, H2O:0.2, O2:0.7, O:1e-4, OH:1e-5, H:2e-5, H2O2:1e-7"
        self.soln.TP = 900, 2 * ct.one_atm

    def finalize(self, rate):
        # perform additional setup after construction (whenever applicable)
        return rate

    def from_parts(self):
        # create reaction rate object from parts
        return self.finalize(self._cls(**self._parts))

    def from_input(self, input=None):
        # create reaction rate object from input_data
        if input is None:
            input = self._input
        else:
            assert isinstance(input, dict)
        return self.finalize(self._cls(input_data=input))

    def from_yaml(self):
        # create reaction rate object from yaml
        return self.finalize(ct.ReactionRate.from_yaml(self._yaml))

    def from_dict(self, input=None):
        # create reaction rate object from dictionary
        if input is None:
            input = self.from_yaml().input_data
        else:
            assert isinstance(input, dict)
        return self.finalize(ct.ReactionRate.from_dict(input))

    def eval(self, rate):
        # evaluate rate expression
        return rate(self.soln.T)

    def check_rate(self, rate):
        # check rates
        assert self._type == rate.type
        assert self._cls.__name__ in f"{rate}"
        value = self.eval(rate)
        assert np.isfinite(value)
        assert value == approx(self.soln.forward_rate_constants[self._index])

    def test_from_parts(self):
        # check constructors (from argument list)
        self.check_rate(self.from_parts())

    def test_from_yaml(self):
        # check constructors (from yaml input)
        self.check_rate(self.from_yaml())

    def test_from_dict(self):
        # check constructors (from dictionary)
        self.check_rate(self.from_dict())

    def test_from_input(self):
        # check constructors (from 'input_data' argument)
        self.check_rate(self.from_input())

    def test_unconfigured(self):
        # check behavior of unconfigured rate object
        rate0 = self.from_input({})
        assert np.isnan(self.eval(rate0))
        input_data = rate0.input_data
        rate1 = self.from_dict(input_data)
        assert rate1.type == self._type
        assert np.isnan(self.eval(rate1))

    def test_roundtrip(self):
        # check round-trip instantiation via input_data
        rate0 = self.from_yaml()
        input_data = rate0.input_data
        rate1 = self.from_dict(input_data)
        self.check_rate(rate1)

    def test_with_units(self):
        # test custom units. Sticking coefficients are dimensionless, so this is only
        # a concern for other rate types. Strip any existing custom units first.
        units = "units: {length: cm, quantity: mol}"
        yaml = re.sub(r"units:.*", "", self._yaml)
        yaml = f"{textwrap.dedent(yaml)}\n{units}"
        if "sticking" not in yaml:
            with pytest.raises(Exception, match="undefined units"):
                ct.ReactionRate.from_yaml(yaml)

    @pytest.mark.usefixtures("has_temperature_derivative_warnings")
    def test_derivative_ddT(self):
        # check temperature derivative against numerical derivative
        deltaT = self.soln.derivative_settings["rtol-delta"]
        deltaT *= self.soln.T
        rate = self.from_yaml()
        k0 = self.eval(rate)

        # derivative at constant pressure
        dcdt = - self.soln.density_mole / self.soln.T
        drate = self.soln.forward_rate_constants_ddT
        drate += self.soln.forward_rate_constants_ddC * dcdt
        self.soln.TP = self.soln.T + deltaT, self.soln.P
        k1 = self.eval(rate)
        assert (k1 - k0) / deltaT == approx(drate[self._index], rel=1e-6)

    def test_derivative_ddP(self):
        # check pressure derivative against numerical derivative
        deltaP = self.soln.derivative_settings["rtol-delta"]
        deltaP *= self.soln.P
        rate = self.from_yaml()
        k0 = self.eval(rate)

        drate = self.soln.forward_rate_constants_ddP
        self.soln.TP = self.soln.T, self.soln.P + deltaP
        k1 = self.eval(rate)
        assert (k1 - k0) / deltaP == approx(drate[self._index], rel=1e-6)

class TestArrheniusRate(ReactionRateTests):
    """Test Arrhenius rate expressions"""

    _cls = ct.ArrheniusRate
    _type = "Arrhenius"
    _index = 0
    _input = {"rate-constant": {"A": 38.7, "b": 2.7, "Ea": 26191840.0}}
    _parts = {"A": 38.7, "b": 2.7, "Ea": 26191840.0}
    _yaml = "rate-constant: {A: 38.7, b: 2.7, Ea: 6260.0 cal/mol}"

    def test_from_parts(self):
        rate = self.from_parts()
        assert self._parts["A"] == rate.pre_exponential_factor
        assert self._parts["b"] == rate.temperature_exponent
        assert self._parts["Ea"] == approx(rate.activation_energy)
        self.check_rate(rate)

    def test_negative_A(self):
        # test reaction rate property
        rate = self.from_parts()
        assert not rate.allow_negative_pre_exponential_factor
        rate.allow_negative_pre_exponential_factor = True
        assert rate.allow_negative_pre_exponential_factor

    def test_standalone(self):
        # test creation with unsupported alternative units
        yaml = "rate-constant: {A: 4.0e+21 cm^6/mol^2/s, b: 0.0, Ea: 1207.72688}"
        with pytest.raises(Exception, match="undefined units"):
            ct.ReactionRate.from_yaml(yaml)

    @pytest.mark.usefixtures("has_temperature_derivative_warnings")
    def test_derivative_ddT_exact(self):
        # check exact derivative against analytical and numerical derivatives
        rate = self.from_parts()
        T = 1000.
        self.soln.TP = T, self.soln.P

        R = ct.gas_constant
        Ea = rate.activation_energy
        b =  rate.temperature_exponent
        A = rate.pre_exponential_factor
        k0 = self.eval(rate)
        assert k0 == approx(A * T**b * np.exp(-Ea/R/T))

        scaled_ddT = (Ea / R / T + b) / T

        dkdT = self.soln.forward_rate_constants_ddT[self._index]
        assert dkdT == approx(k0 * scaled_ddT) # exact

        dT = 1.e-6
        dkdT_numeric = (rate(T + dT) - rate(T)) / dT
        assert dkdT == approx(dkdT_numeric, rel=1.e-6)

class TestBlowersMaselRate(ReactionRateTests):
    """Test Blowers-Masel rate expressions"""

    _cls = ct.BlowersMaselRate
    _type = "Blowers-Masel"
    _index = 6
    _input = {"rate-constant": {"A": 38700, "b": 2.7, "Ea0": 1.0958665856e8, "w": 1.7505856e13}}
    _parts = {"A": 38700, "b": 2.7, "Ea0": 1.0958665856e8, "w": 1.7505856e13}
    _yaml = """
        type: Blowers-Masel
        rate-constant: {A: 38700, b: 2.7, Ea0: 1.0958665856e8, w: 1.7505856e13}
        """

    def eval(self, rate):
        rate.delta_enthalpy = self.soln.delta_enthalpy[self._index]
        with pytest.warns(UserWarning, match="BlowersMaselData::update"):
            return rate(self.soln.T)

    def test_from_parts(self):
        rate = self.from_parts()
        assert self._parts["A"] == rate.pre_exponential_factor
        assert self._parts["b"] == rate.temperature_exponent
        assert self._parts["Ea0"] == approx(rate.activation_energy)
        assert self._parts["w"] == approx(rate.bond_energy)
        self.check_rate(rate)

    def test_negative_A(self):
        # test reaction rate property
        rate = self.from_parts()
        assert not rate.allow_negative_pre_exponential_factor
        rate.allow_negative_pre_exponential_factor = True
        assert rate.allow_negative_pre_exponential_factor

    @pytest.mark.xfail(reason="Change of reaction enthalpy is not considered")
    @pytest.mark.filterwarnings("ignore:.*does not consider.*(enthalpy|electron).*:UserWarning")
    def test_derivative_ddT(self):
        super().test_derivative_ddT()

class TestTwoTempPlasmaRate(ReactionRateTests):
    """Test TwoTempPlasma rate expressions"""

    _cls = ct.TwoTempPlasmaRate
    _type = "two-temperature-plasma"
    _index = 11
    _input = {"rate-constant": {"A": 17283, "b": -3.1, "Ea-gas": -5820000, "Ea-electron": 1081000}}
    _parts = {"A": 17283, "b": -3.1, "Ea_gas": -5820000, "Ea_electron": 1081000}
    _yaml = """
        type: two-temperature-plasma
        rate-constant: {A: 17283, b: -3.1, Ea-gas: -5820 J/mol, Ea-electron: 1081 J/mol}
        """

    def eval(self, rate):
        # check evaluation as a function of temperature and electron temperature
        return rate(self.soln.T, self.soln.Te)

    def test_from_parts(self):
        rate = self.from_parts()
        assert self._parts["A"] == rate.pre_exponential_factor
        assert self._parts["b"] == rate.temperature_exponent
        assert self._parts["Ea_gas"] == approx(rate.activation_energy)
        assert self._parts["Ea_electron"] == approx(rate.activation_electron_energy)
        self.check_rate(rate)

    def test_negative_A(self):
        # test reaction rate property
        rate = self.from_parts()
        assert not rate.allow_negative_pre_exponential_factor
        rate.allow_negative_pre_exponential_factor = True
        assert rate.allow_negative_pre_exponential_factor

    @pytest.mark.filterwarnings("ignore:.*does not consider.*(enthalpy|electron).*:UserWarning")
    def test_derivative_ddT(self):
        # check temperature derivative against numerical derivative
        deltaT = self.soln.derivative_settings["rtol-delta"]
        deltaT *= self.soln.T
        rate = self.from_yaml()
        k0 = self.eval(rate)

        # derivative at constant pressure and constant electron temperature
        dcdt = - self.soln.density_mole / self.soln.T
        drate = self.soln.forward_rate_constants_ddT
        drate += self.soln.forward_rate_constants_ddC * dcdt
        self.soln.TP = self.soln.T + deltaT, self.soln.P
        # Due to Te changes automatically with T, the initial value is used instead.
        k1 = rate(self.soln.T, self.soln.Te - deltaT)
        assert (k1 - k0) / deltaT == approx(drate[self._index], rel=1e-6)


class TestTwoTempPlasmaRateShort(TestTwoTempPlasmaRate):
    """Test TwoTempPlasma rate expressions"""

    _index = 12
    _input = {"rate-constant": {"A": 17283, "b": -3.1}}
    _parts = {"A": 17283, "b": -3.1}
    _yaml = """
        type: two-temperature-plasma
        rate-constant: {A: 17283, b: -3.1, Ea-gas: 0.0 J/mol, Ea-electron: 0.0 J/mol}
        """

    def test_from_parts(self):
        rate = self.from_parts()
        assert self._parts["A"] == rate.pre_exponential_factor
        assert self._parts["b"] == rate.temperature_exponent
        assert rate.activation_energy == approx(0.)
        assert rate.activation_electron_energy == approx(0.)
        self.check_rate(rate)

class VibrationalRelaxationRateTests(ReactionRateTests):
    """Test suite for vibrational relaxation rate expressions."""

    _cls = ct.ReactionRate
    _reference_rate = None
    _reference_ddT = None

    @pytest.fixture(scope='class')
    @classmethod
    def solution(cls):
        return ct.Solution("vibrational-relaxation.yaml", transport_model=None)

    @pytest.fixture(scope='function', autouse=True)
    def setup_test_data(self, solution):
        self.soln = solution
        self.soln.TP = 1200.0, ct.one_atm

    def from_input(self, input=None):
        # Vibrational relaxation rates currently use the generic ReactionRate
        # Python wrapper, so construct hand-written input through the factory.
        if input is None:
            input = self._input
        else:
            assert isinstance(input, dict)
        return self.finalize(ct.ReactionRate.from_dict(input))

    def check_rate(self, rate):
        # Reference values are fixed values calculated independently by hand
        # from the analytical rate expressions at T = 1200 K.
        assert rate.type == self._type
        value = self.eval(rate)
        assert np.isfinite(value)
        assert value == approx(self._reference_rate, rel=1e-12)
        assert value == approx(self.soln.forward_rate_constants[self._index])

    @pytest.mark.skip("construction from parts is not exposed by the generic ReactionRate wrapper")
    def test_from_parts(self):
        pass

    @pytest.mark.skip("deferred construction is not exposed by the generic ReactionRate wrapper")
    def test_unconfigured(self):
        pass

    def test_kinetics_rate(self):
        # Check the rate used by Kinetics against the same independent reference.
        assert (self.soln.forward_rate_constants[self._index]
                == approx(self._reference_rate, rel=1e-12))

    def test_serialization(self):
        # Check that serialization preserves the concrete rate type and does not
        # reintroduce the legacy vibration-model field.
        rate_data = self.from_yaml().input_data
        assert rate_data["type"] == self._type
        assert "vibration-model" not in rate_data

        reaction_data = self.soln.reaction(self._index).input_data
        assert reaction_data["type"] == self._type
        assert "vibration-model" not in reaction_data

        reaction = ct.Reaction.from_dict(reaction_data, kinetics=self.soln)
        assert reaction.rate.type == self._type
        assert (reaction.rate(self.soln.T)
                == approx(self._reference_rate, rel=1e-12))

    def test_derivative_ddT(self):
        # Compare the analytical derivative used by Kinetics against a fixed
        # reference calculated independently by hand.
        dkdT = self.soln.forward_rate_constants_ddT[self._index]

        assert dkdT == approx(self._reference_ddT, rel=1e-10, abs=1e-12)

        # Also compare against a centered numerical derivative of the
        # standalone rate expression.
        rate = self.from_yaml()
        T = self.soln.T
        deltaT = 1e-6 * T

        k_plus = rate(T + deltaT)
        k_minus = rate(T - deltaT)
        dkdT_numeric = (k_plus - k_minus) / (2 * deltaT)

        assert dkdT_numeric == approx(self._reference_ddT, rel=1e-6, abs=1e-12)

class TestConstantVibrationalRelaxationRate(
        VibrationalRelaxationRateTests):
    """Test constant vibrational relaxation rate expressions."""

    _type = "constant-vibrational-relaxation"
    _index = 0
    _input = {
        "type": _type,
        "rate-constant": {"A": 1.0e7},
    }
    _yaml = """
        type: constant-vibrational-relaxation
        rate-constant: {A: 1.0e7}
        """

    # By hand: k = A at T = 1200 K.
    _reference_rate = 1.00000000000000e7

    # By hand: dk/dT = 0.
    _reference_ddT = 0.0


class TestStarikovskiyVibrationalRelaxationRate(
        VibrationalRelaxationRateTests):
    """Test Starikovskiy vibrational relaxation rate expressions."""

    _type = "Starikovskiy-vibrational-relaxation"
    _index = 1
    _input = {
        "type": _type,
        "rate-constant": {
            "A": 6.02214076e20,
            "b": 1.0,
            "C0": -34.03,
            "C13": -33.11,
            "Cm": 0.0,
            "m": 1.0,
            "Cn": 0.0,
            "n": 1.0,
        },
    }
    _yaml = """
        type: Starikovskiy-vibrational-relaxation
        rate-constant: {A: 6.02214076e20, b: 1.0, C0: -34.03,
                        C13: -33.11, Cm: 0.0, m: 1.0, Cn: 0.0, n: 1.0}
        """

    # By hand: k = A T exp(C0 + C13 T^(-1/3)) at T = 1200 K.
    _reference_rate = 5.33002302019430e7

    # By hand:
    # dk/dT = k * [1/T - (C13/3) * T^(-4/3)] at T = 1200 K.
    _reference_ddT = 9.05477678905056e4


class TestCastelaVibrationalRelaxationRate(
        VibrationalRelaxationRateTests):
    """Test Castela vibrational relaxation rate expressions."""

    _type = "Castela-vibrational-relaxation"
    _index = 2
    _input = {
        "type": _type,
        "rate-constant": {
            "a": 229.0,
            "b": 0.0295,
            "reference-pressure": 101325.0,
        },
    }
    _yaml = """
        type: Castela-vibrational-relaxation
        rate-constant: {a: 229.0, b: 0.0295, reference-pressure: 1 atm}
        """

    # By hand: k = (R T / p0) exp(18.42 + a*b - a*T^(-1/3))
    # at T = 1200 K and p0 = 1 atm.
    _reference_rate = 3.69788045480879e3

    # By hand:
    # dk/dT = k * [1/T + (a/3) * T^(-4/3)] at T = 1200 K.
    _reference_ddT = 2.52172079098305e1

    def test_with_units(self):
        # Castela has no user-specified rate coefficient A. Changing the base
        # length and quantity units therefore does not create an undefined
        # standalone rate-coefficient conversion.
        units = "units: {length: cm, quantity: mol}"
        yaml = f"{textwrap.dedent(self._yaml)}\n{units}"
        self.check_rate(ct.ReactionRate.from_yaml(yaml))


class TestMultiStateResolvedVibrationalRelaxationRate(
        VibrationalRelaxationRateTests):
    """Test multi-state-resolved vibrational relaxation rate expressions."""

    _type = "multi-state-resolved-vibrational-relaxation"
    _index = 3
    _input = {
        "type": _type,
        "rate-constant": {
            "A": 6.02e20,
            "b": 1.0,
            "C0": -34.03,
            "C13": 33.11,
            "C23": 0.0,
        },
    }
    _yaml = """
        type: multi-state-resolved-vibrational-relaxation
        rate-constant: {A: 6.02e20, b: 1.0, C0: -34.03,
                        C13: 33.11, C23: 0.0}
        """

    # By hand: k = A T exp(C0 + C13 T^(-1/3) + C23 T^(-2/3))
    # at T = 1200 K.
    _reference_rate = 2.70955744373848e10

    # By hand:
    # dk/dT = k * [1/T - (C13/3) * T^(-4/3)
    #              - (2*C23/3) * T^(-5/3)] at T = 1200 K.
    _reference_ddT = -8.71350709545904e5

class FalloffRateTests(ReactionRateTests):
    """Test Falloff rate expressions"""

    _type = "falloff"
    _n_data = [0] # list of valid falloff coefficient array lengths

    @pytest.fixture(scope='class', autouse=True)
    def setup_falloff_data(self):
        param = self._input["low-P-rate-constant"]
        self._parts["low"] = ct.ArrheniusRate(param["A"], param["b"], param["Ea"])
        param = self._input["high-P-rate-constant"]
        self._parts["high"] = ct.ArrheniusRate(param["A"], param["b"], param["Ea"])

    def eval(self, rate):
        concm = self.soln.third_body_concentrations[self._index]
        return rate(self.soln.T, concm)

    def test_data(self):
        rate = self.from_parts()
        for n in self._n_data:
            rate.falloff_coeffs = np.random.rand(n)

    @pytest.mark.usefixtures("has_temperature_derivative_warnings")
    def test_derivative_ddT(self):
        pert = self.soln.derivative_settings["rtol-delta"]
        deltaT = self.soln.T * pert
        TP = self.soln.TP
        rate = self.from_yaml()
        k0 = self.eval(rate)

        # derivative at constant volume
        drate = self.soln.forward_rate_constants_ddT
        self.soln.TP = self.soln.T * (1 + pert), self.soln.P * (1 + pert)
        k1 = self.eval(rate)
        assert (k1 - k0) / deltaT == approx(drate[self._index], rel=1e-6)

        # derivative at constant pressure
        self.soln.TP = TP
        dcdt = - self.soln.density_mole / self.soln.T
        drate += self.soln.forward_rate_constants_ddC * dcdt
        self.soln.TP = self.soln.T * (1 + pert), self.soln.P
        k1 = self.eval(rate)
        assert (k1 - k0) / deltaT == approx(drate[self._index], rel=1e-6)

    def test_derivative_ddP(self):
        pert = self.soln.derivative_settings["rtol-delta"]
        deltaP = self.soln.P * pert
        rate = self.from_yaml()
        k0 = self.eval(rate)

        # derivative at constant temperature
        drate = self.soln.forward_rate_constants_ddP
        dcdp = self.soln.density_mole / self.soln.P
        drate += self.soln.forward_rate_constants_ddC * dcdp
        self.soln.TP = self.soln.T, self.soln.P + deltaP
        k1 = self.eval(rate)
        assert (k1 - k0) / deltaP == approx(drate[self._index], rel=1e-6)

class TestLindemannRate(FalloffRateTests):
    """Test Lindemann rate expressions"""

    _cls = ct.LindemannRate
    _index = 7
    _parts = {
        "falloff_coeffs": [],
        }
    _input = {
        "type": "falloff",
        "low-P-rate-constant": {"A": 2.3e+12, "b": -0.9, "Ea": -7112800.0},
        "high-P-rate-constant": {"A": 7.4e+10, "b": -0.37, "Ea": 0.0},
        }
    _yaml = """
        type: falloff
        low-P-rate-constant: {A: 2.3e+12, b: -0.9, Ea: -7112800.0}
        high-P-rate-constant: {A: 7.4e+10, b: -0.37, Ea: 0.0}
        """

    def test_falloff_function(self):
        rate = self.from_parts()
        # Falloff-function for Lindemann is unity by definition
        assert np.isclose(rate.falloff_function(300, 0.), 1.)

class TestTroeRate(FalloffRateTests):
    """Test Troe rate expressions"""

    _cls = ct.TroeRate
    _index = 2
    _parts = {"falloff_coeffs": [0.7346, 94.0, 1756.0, 5182.0]}
    _input = {
        "type": "falloff",
        "low-P-rate-constant": {"A": 2.3e+12, "b": -0.9, "Ea": -7112800.0},
        "high-P-rate-constant": {"A": 7.4e+10, "b": -0.37, "Ea": 0.0},
        "Troe": {"A": 0.7346, "T3": 94.0, "T1": 1756.0, "T2": 5182.0},
        }
    _yaml = """
        type: falloff
        low-P-rate-constant: {A: 2.3e+12, b: -0.9, Ea: -7112800.0}
        high-P-rate-constant: {A: 7.4e+10, b: -0.37, Ea: 0.0}
        Troe: {A: 0.7346, T3: 94.0, T1: 1756.0, T2: 5182.0}
        """
    _n_data = [3, 4]

    def test_unexpected_parameter(self):
        yaml = """
            type: falloff
            low-P-rate-constant: {A: 2.3e+12, b: -0.9, Ea: -7112800.0}
            high-P-rate-constant: {A: 7.4e+10, b: -0.37, Ea: 0.0}
            Troe: {A: 0.7346, T3: 94.0, T1: 1756.0, T2: 0.}
            """

        with pytest.warns(UserWarning, match="Unexpected parameter value T2=0"):
            rate = ct.ReactionRate.from_yaml(yaml)

        assert len(rate.falloff_coeffs) == 3


class TestSriRate(FalloffRateTests):
    """Test SRI rate expressions"""

    _cls = ct.SriRate
    _index = 8
    _parts = {"falloff_coeffs": [1.1, 700.0, 1234.0, 56.0, 0.7]}
    _input = {
        "type": "falloff",
        "high-P-rate-constant": {"A": 4.0e+15, "b": -0.5, "Ea": 418400.0},
        "low-P-rate-constant": {"A": 7.0e+20, "b": -1.0, "Ea": 0.0},
        "SRI": {"A": 1.1, "B": 700.0, "C": 1234.0, "D": 56.0, "E": 0.7},
        }
    _yaml = """
        type: falloff
        high-P-rate-constant: {A: 4.0e+15, b: -0.5, Ea: 100.0 cal/mol}
        low-P-rate-constant: {A: 7.0e+20, b: -1.0, Ea: 0.0 cal/mol}
        SRI: {A: 1.1, B: 700.0, C: 1234.0, D: 56.0, E: 0.7}
        """
    _n_data = [3, 5]

class TestTsangRate(FalloffRateTests):
    """Test Tsang rate expressions"""

    _cls = ct.TsangRate
    _index = 9
    _parts = {"falloff_coeffs": [0.95, -1.0e-04]}
    _input = {
        "type": "falloff",
        "high-P-rate-constant": {"A": 4.0e+15, "b": -0.5, "Ea": 418400.0},
        "low-P-rate-constant": {"A": 7.0e+20, "b": -1.0, "Ea": 0.0},
        "Tsang": {"A": 0.95, "B": -1.0e-04}
        }
    _yaml = """
        type: falloff
        high-P-rate-constant: {A: 4.0e+15, b: -0.5, Ea: 100.0 cal/mol}
        low-P-rate-constant: {A: 7.0e+20, b: -1.0, Ea: 0.0 cal/mol}
        Tsang: {A: 0.95, B: -1.0e-04}
        """
    _n_data = [1, 2]


class TestPlogRate(ReactionRateTests):
    """Test Plog rate expressions"""

    _cls = ct.PlogRate
    _type = "pressure-dependent-Arrhenius"
    _index = 3
    _input = {"rate-constants": [
        {"P": 1013.25, "A": 1.2124e+16, "b": -0.5779, "Ea": 45491376.8},
        {"P": 101325., "A": 4.9108e+31, "b": -4.8507, "Ea": 103649395.2},
        {"P": 1013250., "A": 1.2866e+47, "b": -9.0246, "Ea": 166508556.0},
        {"P": 10132500., "A": 5.9632e+56, "b": -11.529, "Ea": 220076726.4}]}
    _yaml = """
        type: pressure-dependent-Arrhenius
        rate-constants:
        - {P: 0.01 atm, A: 1.2124e+16, b: -0.5779, Ea: 1.08727e+04 cal/mol}
        - {P: 1.0 atm, A: 4.9108e+31, b: -4.8507, Ea: 2.47728e+04 cal/mol}
        - {P: 10.0 atm, A: 1.2866e+47, b: -9.0246, Ea: 3.97965e+04 cal/mol}
        - {P: 100.0 atm, A: 5.9632e+56, b: -11.529, Ea: 5.25996e+04 cal/mol}
        """

    @pytest.fixture(scope='function', autouse=True)
    def setup_plog_data(self):
        self._parts = {
            "rates": [(rc["P"], ct.ArrheniusRate(rc["A"], rc["b"], rc["Ea"]))
                      for rc in self._input["rate-constants"]],
            }

    def eval(self, rate):
        # check evaluation as a function of temperature and pressure
        return rate(self.soln.T, self.soln.P)

    def test_get_rates(self):
        # test getter for property rates
        rate = self.from_parts()
        rates = rate.rates
        assert isinstance(rates, list)

        other = self._input["rate-constants"]
        assert len(rates) == len(other)
        for index, item in enumerate(rates):
            P, rate = item
            assert P == approx(other[index]["P"])
            assert rate.pre_exponential_factor == approx(other[index]["A"])
            assert rate.temperature_exponent == approx(other[index]["b"])
            assert rate.activation_energy == approx(other[index]["Ea"])

    def test_set_rates(self):
        # test setter for property rates
        other = [
            {"P": 100., "A": 1.2124e+16, "b": -1., "Ea": 45491376.8},
            {"P": 10000., "A": 4.9108e+31, "b": -2., "Ea": 103649395.2},
            {"P": 1000000., "A": 1.2866e+47, "b": -3., "Ea": 166508556.0}]
        rate = ct.PlogRate([(o["P"], ct.ArrheniusRate(o["A"], o["b"], o["Ea"]))
                            for o in other])
        rates = rate.rates
        assert len(rates) == len(other)

        for index, item in enumerate(rates):
            P, rate = item
            assert P == approx(other[index]["P"])
            assert rate.pre_exponential_factor == approx(other[index]["A"])
            assert rate.temperature_exponent == approx(other[index]["b"])
            assert rate.activation_energy == approx(other[index]["Ea"])

    def test_no_rates(self):
        # test instantiation of empty rate
        rate = ct.PlogRate()
        assert isinstance(rate.rates, list)

    def test_standalone(self):
        yaml = """
            type: pressure-dependent-Arrhenius
            rate-constants:
            - {P: 0.01 atm, A: 1.2124e+16, b: -0.5779, Ea: 1.08727e+04 cal/mol}
            - {P: 1.0 atm, A: 4.9108e+31 cm^6/mol^2/s, b: -4.8507, Ea: 2.47728e+04 cal/mol}
            - {P: 10.0 atm, A: 1.2866e+47, b: -9.0246, Ea: 3.97965e+04 cal/mol}
            - {P: 100.0 atm, A: 5.9632e+56, b: -11.529, Ea: 5.25996e+04 cal/mol}
            """
        with pytest.raises(Exception, match="undefined units"):
            ct.ReactionRate.from_yaml(yaml)


class TestChebyshevRate(ReactionRateTests):
    """Test Chebyshev rate expressions"""

    _cls = ct.ChebyshevRate
    _type = "Chebyshev"
    _index = 4
    _input = {"data": [[8.2883, -1.1397, -0.12059, 0.016034],
                       [1.9764, 1.0037, 0.0072865, -0.030432],
                       [0.3177, 0.26889, 0.094806, -0.0076385]],
              "pressure-range": [1000.0, 10000000.0],
              "temperature-range": [290.0, 3000.0]}
    _yaml = """
        type: Chebyshev
        temperature-range: [290.0, 3000.0]
        pressure-range: [9.869232667160128e-03 atm, 98.69232667160128 atm]
        data:
        - [8.2883, -1.1397, -0.12059, 0.016034]
        - [1.9764, 1.0037, 7.2865e-03, -0.030432]
        - [0.3177, 0.26889, 0.094806, -7.6385e-03]
        """

    @pytest.fixture(scope='function', autouse=True)
    def setup_chebyshev_data(self):
        self._parts = {
            "pressure_range": self._input["pressure-range"],
            "temperature_range": self._input["temperature-range"],
            "data": self._input["data"],
        }

    def eval(self, rate):
        # check evaluation as a function of temperature and pressure
        return rate(self.soln.T, self.soln.P)

    def test_from_parts(self):
        rate = self.from_parts()
        temperature_range = self._parts["temperature_range"]
        assert temperature_range[0] == rate.temperature_range[0]
        assert temperature_range[1] == rate.temperature_range[1]
        pressure_range = self._parts["pressure_range"]
        assert pressure_range[0] == rate.pressure_range[0]
        assert pressure_range[1] == rate.pressure_range[1]
        assert np.all(self._parts["data"] == rate.data)
        assert rate.n_pressure == rate.data.shape[1]
        assert rate.n_temperature == rate.data.shape[0]


class TestLinearBurkeRate(ReactionRateTests):
    _cls = ct.LinearBurkeRate
    _type = "linear-Burke"
    _index = 14
    _input = {
        "colliders": [
            {"name": "M",
             "type": "pressure-dependent-Arrhenius",
             "rate-constants": [
                 {"P": 10132.5, "A": 5.13043e+15, "b": -2.80388, "Ea": 5.08801e+02 * 4184},
                 {"P": 101325.0, "A": 5.47458e+16, "b": -2.81214, "Ea": 5.50629e+02 * 4184},
                 {"P": 1013250.0, "A": 1.04665e+18, "b": -2.89077, "Ea": 8.27164e+02 * 4184},
             ],
            },
            {"name": "H2O",
             "efficiency": {"A": 10, "b": 0, "Ea": 0}},
            {"name": "O2",
             "type": "falloff",
             "efficiency": {"A": 1.24932e+02, "b": -5.93263e-01, "Ea": 5.40921e+02 * 4184},
             "low-P-rate-constant": [6.366e+20, -1.72, 524.8 * 4184],
             "high-P-rate-constant": [4.7e+12, 0.44, 0.0],
             "Troe": {"A": 0.5, "T3": 1.0e-30, "T1": 1.0e+30}
            },
        ]
    }
    _yaml = """
        units: {activation-energy: cal/mol}
        type: linear-Burke
        colliders:
        - name: M
          type: pressure-dependent-Arrhenius
          rate-constants:
          - {P: 1.000e-01 atm, A: 5.13043e+15, b: -2.80388e+00, Ea: 5.08801e+02}
          - {P: 1.000e+00 atm, A: 5.47458e+16, b: -2.81214e+00, Ea: 5.50629e+02}
          - {P: 1.000e+01 atm, A: 1.04665e+18, b: -2.89077e+00, Ea: 8.27164e+02}
        - name: H2O
          efficiency: {A: 10, b: 0, Ea: 0}
        - name: O2
          type: falloff
          efficiency: {A: 1.24932e+02, b: -5.93263e-01, Ea: 5.40921e+02}
          low-P-rate-constant: {A: 6.366e+20, b: -1.72, Ea: 524.8}
          high-P-rate-constant: {A: 4.7e+12, b: 0.44, Ea: 0.0}
          Troe: {A: 0.5, T3: 1.0e-30, T1: 1.0e+30}
    """

    @pytest.mark.skip("construction from parts not yet supported")
    def test_from_parts(self):
        pass

    @pytest.mark.skip("deferred construction not yet supported")
    def test_unconfigured(self):
        pass

    def eval(self, rate):
        # Rate can only be evaluated in the context of a Kinetics object
        gas = ct.Solution(thermo='ideal-gas', kinetics='bulk',
                          species=self.soln.species())
        gas.add_reaction(ct.Reaction(equation='H + O = OH', rate=rate))
        gas.TPX = self.soln.TPX
        return gas.forward_rate_constants[0]

    @pytest.mark.parametrize("section,message", [
        ("no-colliders", "'colliders' key missing"),
        ("no-name-first", "'name' key missing from collider entry"),
        ("no-name-later", "'name' key missing from collider entry"),
        ("no-M", "The first collider must be 'M'"),
        ("missing-eig0", "Collider 'H2O' lacks an 'eig0' key"),
        ("missing-efficiency", "Collider 'H2O' lacks an 'efficiency' key."),
        ("eig0-and-efficiency", "Collider 'AR' cannot contain both"),
        ("missing-M-rate", "'type' key missing for 'M'"),
        ("bad-M-rate", "Collider 'M' must be specified"),
        ("bad-M-efficiency", "not necessary to provide an 'efficiency' for 'M'"),
        ("bad-other-rate", "Collider 'H2O': 'Arrhenius' rate parameterization"),
        ("negative-efficiency", "Invalid 'efficiency' entry for collider 'AR'"),
    ])
    def test_input_errors(self, section, message):
        with pytest.raises(ct.CanteraError, match=message):
            ct.Reaction.list_from_file("linearBurke-test.yaml", self.soln,
                                       f"reactions-{section}")

    def test_serialization1(self):
        gas = ct.Solution("linearBurke-test.yaml", "linear-Burke_mechanism")
        Mdata = []
        for R in gas.reactions():
            R.clear_user_data()
            colliders = R.input_data["colliders"]
            assert colliders[0]["name"] == "M"
            Mdata.append(colliders[0])

        assert Mdata[0]["type"] == "pressure-dependent-Arrhenius"
        assert len(Mdata[0]["rate-constants"]) == 9
        assert Mdata[1]["type"] == "falloff"
        assert "Troe" in Mdata[1]
        assert Mdata[2]["type"] == "Chebyshev"
        assert Mdata[2]["data"][0][0] == approx(-1.5843e+01)

    def test_serialization2(self):
        gas = ct.Solution("linearBurke-test.yaml", "linear-Burke-complex")
        rdata = []
        for R in gas.reactions():
            R.clear_user_data()
            rdata.append(R.input_data)
        colliders = rdata[0]["colliders"]

        for field in ["type", "temperature-range", "pressure-range", "data"]:
            assert colliders[0][field] == rdata[1][field], field
        for field in ["type", "rate-constants"]:
            assert colliders[1][field] == rdata[2][field], field
        for field in ["type", "low-P-rate-constant", "high-P-rate-constant", "Troe"]:
            assert colliders[2][field] == rdata[3][field], field
        for field in ["type", "temperature-range", "pressure-range", "data"]:
            assert colliders[3][field] == rdata[1][field], field
        assert colliders[4] == {"name": "R6", "efficiency": {"A": 7, "b": 0, "Ea": 0}}


class SurfaceReactionRateTests(ReactionRateTests):
    """Test suite for surface reaction rate expressions"""

    @pytest.fixture(scope='class', autouse=True)
    def solution(self):
        return ct.Interface("kineticsfromscratch.yaml", "Pt_surf", transport_model=None)

    @pytest.fixture(scope='function', autouse=True)
    def setup_test_data(self, solution):
        self.soln = solution
        self.gas = self.soln.adjacent['ohmech']
        self.soln.TP = 900, ct.one_atm
        self.gas.X = "H2:0.05, H2O:0.01, O:1e-4, OH: 1e5, H:2e-5, O2:0.21, AR:0.79"
        self.gas.TP = 900, ct.one_atm

    def eval(self, rate, species=True):
        # evaluate rate expression
        if species:
            rate.set_species(self.soln.species_names)
        rate.site_density = self.soln.site_density
        assert rate.site_density == self.soln.site_density
        if "Blowers-Masel" in self._type:
            rate.delta_enthalpy = self.soln.delta_enthalpy[self._index]
        with pytest.warns(UserWarning, match="InterfaceData::update"):
            return rate(self.soln.T, self.soln.coverages)

    def from_parts(self):
        rate = super().from_parts()
        if "coverage-dependencies" in self._input:
            rate.coverage_dependencies = self._input["coverage-dependencies"]
        return rate

    def test_no_species(self):
        # evaluate rate expression without providing species
        rate = self.from_yaml()
        value = self.eval(rate, species=False)
        if "coverage-dependencies" in self._input:
            assert np.isnan(value)
        else:
            assert np.isfinite(value)

    def test_from_parts(self):
        rate = self.from_parts()
        assert self._parts["A"] == rate.pre_exponential_factor
        assert self._parts["b"] == rate.temperature_exponent
        if "Ea" in self._parts:
            assert self._parts["Ea"] == approx(rate.activation_energy)
        else:
            assert self._parts["w"] == approx(rate.bond_energy)
        self.check_rate(rate)

    @pytest.mark.skip("Derivative is not supported")
    def test_derivative_ddT(self):
        pass

    @pytest.mark.skip("Derivative is not supported")
    def test_derivative_ddP(self):
        pass

class StickingReactionRateTests(SurfaceReactionRateTests):
    """Test suite for surface reaction rate expressions"""

    _sticking_species = None
    _sticking_order = None

    def finalize(self, rate):
        weight = self.gas.molecular_weights[self.gas.species_index(self._sticking_species)]
        rate.sticking_species = self._sticking_species
        rate.sticking_order = self._sticking_order
        rate.sticking_weight = weight
        return rate

    def from_parts(self):
        rate = super().from_parts()
        rate.motz_wise_correction = "Motz-Wise" in self._input
        return self.finalize(rate)

    def test_sticking_coeffs(self):
        rate = self.from_yaml()
        species = self._sticking_species
        weight = self.gas.molecular_weights[self.gas.species_index(self._sticking_species)]
        assert rate.sticking_species == self._sticking_species
        assert rate.sticking_order == self._sticking_order
        assert rate.sticking_weight == approx(weight)

class TestSurfaceArrheniusRate(SurfaceReactionRateTests):
    """Test interface-Arrhenius rate expressions without coverage dependency"""

    _cls = ct.InterfaceArrheniusRate
    _type = "interface-Arrhenius"
    _index = 0
    _input = {"rate-constant": {"A": 3.7e+20, "b": 0, "Ea": 1.15e7}}
    _parts = _input["rate-constant"]
    _yaml = """
        rate-constant: {A: 3.7e+20, b: 0, Ea: 11500 J/mol}
        type: interface-Arrhenius
        """

class TestInterfaceArrheniusRate(SurfaceReactionRateTests):
    """Test interface-Arrhenius rate expressions with coverage dependency"""

    _cls = ct.InterfaceArrheniusRate
    _type = "interface-Arrhenius"
    _index = 1
    _input = {
        "rate-constant": {"A": 3.7e+20, "b": 0, "Ea": 213200000.},
        "coverage-dependencies": {"O(S)": {"a": 0.0, "m": 0.0, "E": -60000000.}},
    }
    _parts = _input["rate-constant"]
    _yaml = """
        rate-constant: {A: 3.7e+20, b: 0, Ea: 213200 J/mol}
        coverage-dependencies:
          O(S): {a: 0.0, m: 0.0, E: -6.0e+04 J/mol}
        type: interface-Arrhenius
        """

class TestStickingRate(StickingReactionRateTests):
    """Test surface-sticking rate expressions without coverage dependency"""

    _cls = ct.StickingArrheniusRate
    _type = "sticking-Arrhenius"
    _index = 2
    _input = {"sticking-coefficient": {"A": 1., "b": 0, "Ea": 0}}
    _parts = _input["sticking-coefficient"]
    _sticking_species = "H"
    _sticking_order = 1.0
    _yaml = """
        sticking-coefficient: {A: 1.0, b: 0, Ea: 0}
        type: sticking-Arrhenius
        """

class TestCoverageStickingRate(StickingReactionRateTests):
    """Test sticking rate expressions with coverage dependency"""

    _cls = ct.StickingArrheniusRate
    _type = "sticking-Arrhenius"
    _index = 3
    _input = {
        "sticking-coefficient": {"A": 0.046, "b": 0, "Ea": 0},
        "coverage-dependencies": {"PT(S)": {"a": 0.0, "m": -1.0, "E": 0.0}},
    }
    _parts = _input["sticking-coefficient"]
    _sticking_species = "H2"
    _sticking_order = 2.0
    _yaml = """
        sticking-coefficient: {A: 0.046, b: 0, Ea: 0}
        coverage-dependencies:
          PT(S): {a: 0.0, m: -1.0, E: 0.0}
        type: sticking-Arrhenius
        """

class TestMotzWiseStickingRate(StickingReactionRateTests):
    """Test interface reaction with coverages"""

    _cls = ct.StickingArrheniusRate
    _type = "sticking-Arrhenius"
    _index = 4
    _input = {
        "sticking-coefficient": {"A": 1., "b": 0, "Ea": 0.},
        "Motz-Wise": True,
    }
    _parts = _input["sticking-coefficient"]
    _sticking_species = "OH"
    _sticking_order = 1.0
    _yaml = """
        sticking-coefficient: {A: 1.0, b: 0, Ea: 0}
        Motz-Wise: true
        type: sticking-Arrhenius
        """

class TestSurfaceBMRate(SurfaceReactionRateTests):
    """Test coverage-Blowers-Masel rate expressions with coverage dependency"""

    _cls = ct.InterfaceBlowersMaselRate
    _type = "interface-Blowers-Masel"
    _index = 5
    _input = {
        "rate-constant": {"A": 3.7e+20, "b": 0, "Ea0": 67400000.0, 'w': 1000000000.0},
    }
    _parts = _input["rate-constant"]
    _yaml = """
        rate-constant: {A: 3.7e+20, b: 0, Ea0: 67400000.0, w: 1000000000.0}
        type: interface-Blowers-Masel
        """

class TestSurfaceBMRate(SurfaceReactionRateTests):
    """Test coverage-Blowers-Masel rate expressions with coverage dependency"""

    _cls = ct.InterfaceBlowersMaselRate
    _type = "interface-Blowers-Masel"
    _index = 6
    _input = {
        "rate-constant": {"A": 3.7e+20, "b": 0, "Ea0": 67400000.0, 'w': 1000000000.0},
        "coverage-dependencies": {"H(S)": {"a": 0.0, "m": 0.0, "E": -6000000.0}},
    }
    _parts = _input["rate-constant"]
    _yaml = """
        rate-constant: {A: 3.7e+20, b: 0, Ea0: 67400000.0, w: 1000000000.0}
        coverage-dependencies:
          H(S): {a: 0.0, m: 0.0, E: -6000000.0}
        type: interface-Blowers-Masel
        """

class TestBMStickate(StickingReactionRateTests):
    """Test coverage-Blowers-Masel stick expressions with coverage dependency"""

    _cls = ct.StickingBlowersMaselRate
    _type = "sticking-Blowers-Masel"
    _index = 7
    _input = {
        "sticking-coefficient": {"A": 1., "b": 0., "Ea0": 0., 'w': 100000.},
        "Motz-Wise": True,
    }
    _parts = _input["sticking-coefficient"]
    _sticking_species = "OH"
    _sticking_order = 1.0
    _yaml = """
        sticking-coefficient: {A: 1.0, b: 0, Ea0: 0, w: 100000}
        Motz-Wise: true
        type: sticking-Blowers-Masel
        """


@pytest.fixture(scope='class')
def setup_reaction_tests(request):
    request.cls.soln = ct.Solution("kineticsfromscratch.yaml", transport_model=None)
    request.cls.species = request.cls.soln.species()
    request.cls.adj = []

@pytest.fixture(scope='function')
def reaction_data(request, setup_reaction_tests):
    request.cls.soln.X = "H2:0.1, H2O:0.2, O2:0.7, O:1e-4, OH:1e-5, H:2e-5"
    request.cls.soln.TP = 900, 2*ct.one_atm
    request.cls.adj = []

class ReactionTests:
    """Test suite for reaction expressions"""

    _cls = ct.Reaction # reaction object to be tested
    _rate_cls = None # corresponding reaction rate type
    _equation = None # reaction equation string
    _rate = None # parameters for reaction rate object constructor
    _3rd_body = None # object representing third-body collider
    _rate_obj = None # reaction rate object
    _kwargs = {} # additional parameters required by constructor
    _index = None # index of reaction in "kineticsfromscratch.yaml"
    _rate_type = None # name of reaction rate type
    _yaml = None # YAML parameterization
    _rc_units = None # Units of the rate coefficient

    def eval_rate(self, rate):
        # evaluate rate expression
        return rate(self.soln.T)

    def finalize(self, rxn):
        # perform additional setup after construction (whenever applicable)
        return rxn

    def from_yaml(self):
        # create reaction object from yaml
        rxn = self.finalize(ct.Reaction.from_yaml(self._yaml, kinetics=self.soln))
        return self.finalize(rxn)

    def from_dict(self):
        # create reaction rate object from input data
        input_data = self.from_yaml().input_data
        rxn = ct.Reaction.from_dict(input_data, kinetics=self.soln)
        return self.finalize(rxn)

    def from_empty(self):
        # create reaction object with an "empty" rate of the correct type
        rxn = ct.Reaction(equation=self._equation,
                          rate=self._rate_cls(), third_body=self._3rd_body)
        return self.finalize(rxn)

    def from_rate(self, rate):
        # create reaction object from dictionary
        rxn = ct.Reaction(equation=self._equation,
                          rate=rate, third_body=self._3rd_body)
        return self.finalize(rxn)

    def from_parts(self):
        # create reaction rate object from parts
        orig = self.soln.reaction(self._index)
        rxn = ct.Reaction(orig.reactants, orig.products,
                          rate=self._rate_obj, third_body=self._3rd_body)
        rxn.reversible = "<=>" in self._equation
        return self.finalize(rxn)

    def check_rate(self, rate_obj):
        rate = self.eval_rate(rate_obj)
        assert rate == approx(self.soln.forward_rate_constants[self._index])

    def check_rxn(self, rxn):
        # helper function that checks reaction configuration
        ix = self._index
        assert rxn.reactants == self.soln.reaction(ix).reactants
        assert rxn.products == self.soln.reaction(ix).products
        self.check_rate(rxn.rate)

        if self.soln.thermo_model.lower() == "ideal-surface":
            sol2 = ct.Interface(thermo="ideal-surface", kinetics="surface",
                                species=self.species, reactions=[rxn], adjacent=self.adj)
            sol2.site_density = self.soln.site_density
            sol2.coverages = self.soln.coverages
            sol2.TP = self.soln.TP
        else:
            sol2 = ct.Solution(thermo=self.soln.thermo_model, kinetics=self.soln.kinetics_model,
                               species=self.species, reactions=[rxn])
            # need to setup electron energy distribution for plasma
            if self.soln.thermo_model == 'plasma':
                sol2.electron_energy_distribution_type = 'discretized'
                sol2.normalize_electron_energy_distribution_enabled = False
                sol2.set_discretized_electron_energy_distribution(
                    self.soln.electron_energy_levels,
                    self.soln.electron_energy_distribution
                )
            sol2.TPX = self.soln.TPX
        self.check_solution(sol2)

    def check_solution(self, sol2):
        # helper function that checks evaluation of reaction rates
        ix = self._index
        assert (sol2.forward_rate_constants[0]
                == approx(self.soln.forward_rate_constants[ix]))
        assert (sol2.net_rates_of_progress[0]
                == approx(self.soln.net_rates_of_progress[ix]))

    def test_rate(self):
        # check consistency of reaction rate and forward rate constant
        self.check_rate(self._rate_obj)

    def test_from_rate(self):
        # check instantiation from keywords / rate defined by dictionary
        self.check_rxn(self.from_rate(self._rate))

    def test_from_rate_obj(self):
        # check instantiation from keywords / rate provided as object
        self.check_rxn(self.from_rate(self._rate_obj))

    def test_from_parts(self):
        # check instantiation from parts (reactants, products, rate expression)
        self.check_rxn(self.from_parts())

    def test_from_yaml(self):
        # check constructors (from yaml input)
        self.check_rxn(self.from_yaml())

    def test_from_dict(self):
        # check instantiation from a yaml dictionary (input_data)
        self.check_rxn(self.from_dict())

    def test_add_rxn(self):
        # check adding new reaction to solution
        if self._yaml is not None:
            rxn = self.from_yaml()
        else:
            rxn = self.from_rate(self._rate_obj)
        if self.soln.thermo_model.lower() == "ideal-surface":
            sol2 = ct.Interface(thermo="ideal-surface", kinetics="surface",
                                species=self.species, reactions=[], adjacent=self.adj)
            sol2.site_density = self.soln.site_density
            sol2.coverages = self.soln.coverages
            sol2.TP = self.soln.TP
        else:
            sol2 = ct.Solution(thermo=self.soln.thermo_model,
                               kinetics=self.soln.kinetics_model,
                               species=self.species, reactions=[])
            sol2.TPX = self.soln.TPX
            # need to setup electron energy distribution for plasma
            if self.soln.thermo_model == 'plasma':
                sol2.electron_energy_distribution_type = 'discretized'
                sol2.normalize_electron_energy_distribution_enabled = False
                sol2.set_discretized_electron_energy_distribution(
                    self.soln.electron_energy_levels,
                    self.soln.electron_energy_distribution
                )
        sol2.add_reaction(rxn)
        self.check_solution(sol2)

    def test_raises_invalid_rate(self):
        # check exception for instantiation from keywords / invalid rate
        with pytest.raises(TypeError):
            self.from_rate(tuple())
        with pytest.raises(TypeError):
            self.from_rate("spam")
        with pytest.raises(TypeError):
            self.from_rate(False)
        with pytest.raises(TypeError):
            self.from_rate(1.)

    def test_no_rate(self):
        # check behavior for instantiation from keywords / no rate
        rxn = self.from_empty()
        assert np.isnan(self.eval_rate(rxn.rate))

        with pytest.raises(ct.CanteraError, match="validate"):
            ct.Solution(thermo=self.soln.thermo_model,
                        kinetics=self.soln.kinetics_model,
                        species=self.species, reactions=[rxn], adjacent=self.adj)

    def test_replace_rate(self):
        # check replacing reaction rate expression
        if self._yaml is not None:
            rxn = self.from_yaml()
        else:
            rxn = self.from_rate(self._rate_obj)
        rxn = self.from_empty()
        rxn.rate = self._rate_obj
        self.check_rxn(rxn)

    def test_roundtrip(self):
        # check round-trip instantiation via input_data
        rxn = self.from_rate(self._rate_obj)
        rate_input_data = rxn.rate.input_data
        rate_obj = rxn.rate.__class__(input_data=rate_input_data)
        rxn2 = self.from_rate(rate_obj)
        self.check_rxn(rxn2)

    def test_rate_coeff_units(self):
        rxn = self.from_yaml()
        assert str(rxn.rate_coeff_units) == str(self._rc_units)

    def test_rate_conversion_units(self):
        rxn = self.from_yaml()
        assert str(rxn.rate.conversion_units) == str(self._rc_units)

    def check_equal(self, one, two):
        # helper function for deprecation tests
        assert type(one) == type(two)
        if isinstance(one, (list, tuple, np.ndarray)):
            assert one == approx(two)
        elif isinstance(one, (dict, str)):
            assert one == two
        else:
            assert one == approx(two)

@pytest.fixture(scope='class')
def setup_elementary_tests(request, setup_reaction_tests):
    """
    Uses the base class's fixture as a dependency to make sure the
    execution order is correct.
    """
    request.cls._rate_obj = ct.ArrheniusRate(**request.cls._rate)

@pytest.mark.usefixtures("setup_elementary_tests")
class TestElementary(ReactionTests):
    # test elementary reaction

    _rate_cls = ct.ArrheniusRate
    _equation = "H2 + O <=> H + OH"
    _rate = {"A": 38.7, "b": 2.7, "Ea": 2.619184e+07}
    _index = 0
    _rate_type = "Arrhenius"
    _yaml = """
        equation: O + H2 <=> H + OH
        type: elementary
        rate-constant: {A: 38.7, b: 2.7, Ea: 6260.0 cal/mol}
        """
    _rc_units = ct.Units("m^3 / kmol / s")


@pytest.mark.usefixtures("setup_elementary_tests")
class TestThreeBody(TestElementary):
    # test three-body reaction

    _equation = "2 O + M <=> O2 + M"
    _rate = {"A": 1.2e11, "b": -1.0, "Ea": 0.0}
    _3rd_body = ct.ThirdBody(efficiencies={"H2": 2.4, "H2O": 15.4, "AR": 0.83})
    _index = 1
    _yaml = """
        equation: 2 O + M <=> O2 + M
        # type: three-body # optional
        rate-constant: {A: 1.2e+11, b: -1.0, Ea: 0.0 cal/mol}
        efficiencies: {H2: 2.4, H2O: 15.4, AR: 0.83}
        """
    _rc_units = ct.Units("m^6 / kmol^2 / s")

    def test_efficiencies(self):
        # check efficiencies
        rxn = self.from_rate(self._rate_obj)
        assert rxn.third_body.efficiencies == self._3rd_body.efficiencies

    def test_serialization_type(self):
        # test serialization output
        rxn = self.from_yaml()
        assert "type" not in rxn.input_data
        orig = self.soln.reaction(self._index)
        assert "type" in orig.input_data
        assert orig.input_data["type"] == "three-body"


class TestImplicitThreeBody(TestThreeBody):
    # test three-body reactions with explicit collision partner

    _equation = "H + 2 O2 <=> HO2 + O2"
    _rate = {"A": 2.08e+19, "b": -1.24, "Ea": 0.0}
    _3rd_body = ct.ThirdBody("O2")
    _index = 5
    _yaml = """
        equation: H + 2 O2 <=> HO2 + O2
        rate-constant: {A: 2.08e+19, b: -1.24, Ea: 0.0}
        """
    _rc_units = ct.Units("m^6 / kmol^2 / s")

    def test_efficiencies(self):
        # overload of default tester
        rxn = self.from_rate(self._rate_obj)
        assert rxn.third_body.efficiencies == {"O2": 1.}
        assert rxn.third_body.default_efficiency == 0.

    def test_serialization_type(self):
        # test serialization output
        rxn = self.from_yaml()
        assert "type" not in rxn.input_data
        assert "efficiencies" not in rxn.input_data
        orig = self.soln.reaction(self._index)
        assert "type" not in orig.input_data
        assert "efficiencies" not in orig.input_data


@pytest.mark.usefixtures("setup_reaction_tests")
class TestTwoTempPlasma(ReactionTests):
    # test two-temperature plasma reaction

    _rate_cls = ct.TwoTempPlasmaRate
    _rate_type = "two-temperature-plasma"
    _equation = "O + H => O + H"
    _rate = {"A": 17283, "b": -3.1, "Ea_gas": -5820000, "Ea_electron": 1081000}
    _rate_obj = ct.TwoTempPlasmaRate(A=17283, b=-3.1, Ea_gas=-5820000, Ea_electron=1081000)
    _index = 11
    _yaml = """
        equation: O + H => O + H
        type: two-temperature-plasma
        rate-constant: {A: 17283, b: -3.1, Ea-gas: -5820 J/mol, Ea-electron: 1081 J/mol}
        """
    _rc_units = ct.Units("m^3 / kmol / s")

    def eval_rate(self, rate):
        return rate(self.soln.T, self.soln.Te)

    def test_reversible(self):
        orig = self.soln.reaction(self._index)
        rxn = ct.Reaction(orig.reactants, orig.products, rate=self._rate_obj)
        with pytest.raises(ct.CanteraError, match="does not support reversible"):
            self.check_rxn(rxn)

@pytest.mark.usefixtures("setup_reaction_tests")
class TestBlowersMasel(ReactionTests):
    # test elementary version of Blowers-Masel reaction

    _rate_cls = ct.BlowersMaselRate
    _rate_type = "Blowers-Masel"
    _equation = "O + H2 <=> H + OH"
    _rate = {"A": 38700, "b": 2.7, "Ea0": 1.0958665856e8, "w": 1.7505856e13}
    _rate_obj = ct.BlowersMaselRate(A=38700, b=2.7, Ea0=1.0958665856e8, w=1.7505856e13)
    _index = 6
    _yaml = """
        equation: O + H2 <=> H + OH
        type: Blowers-Masel
        rate-constant: {A: 38700, b: 2.7, Ea0: 2.619184e4 cal/mol, w: 4.184e9 cal/mol}
        """
    _rc_units = ct.Units("m^3 / kmol / s")

    def eval_rate(self, rate):
        rate.delta_enthalpy = self.soln.delta_enthalpy[self._index]
        with pytest.warns(UserWarning, match="BlowersMaselData::update"):
            return rate(self.soln.T)


class TestThreeBodyBlowersMasel(TestBlowersMasel):
    # test three-body version of Blowers-Masel reaction

    _equation = "O + H2 + M <=> H2O + M"
    _3rd_body = ct.ThirdBody()
    _index = 13
    _yaml = """
        equation: O + H2 + M <=> H2O + M
        type: Blowers-Masel
        rate-constant: {A: 38700, b: 2.7, Ea0: 2.619184e4 cal/mol, w: 4.184e9 cal/mol}
        """
    _rc_units = ct.Units("m^6 / kmol^2 / s")


@pytest.fixture(scope='class')
def setup_troe_tests(request, setup_reaction_tests):
    param = request.cls._rate["low_P_rate_constant"]
    low = ct.ArrheniusRate(param["A"], param["b"], param["Ea"])
    param = request.cls._rate["high_P_rate_constant"]
    high = ct.ArrheniusRate(param["A"], param["b"], param["Ea"])
    param = request.cls._rate["Troe"]
    data = [param["A"], param["T3"], param["T1"], param["T2"]]
    request.cls._rate_obj = ct.TroeRate(low=low, high=high, falloff_coeffs=data)

@pytest.mark.usefixtures("setup_troe_tests")
class TestTroe(ReactionTests):
    # test Troe falloff reaction

    _rate_cls = ct.TroeRate
    _equation = "2 OH (+ M) <=> H2O2 (+ M)"
    _rate = {
        "type": "falloff",
        "low_P_rate_constant": {"A": 2.3e+12, "b": -0.9, "Ea": -7112800.0},
        "high_P_rate_constant": {"A": 7.4e+10, "b": -0.37, "Ea": 0.0},
        "Troe": {"A": 0.7346, "T3": 94.0, "T1": 1756.0, "T2": 5182.0}
        }
    _3rd_body = ct.ThirdBody("(+M)", efficiencies={"AR": 0.7, "H2": 2.0, "H2O": 6.0})
    _index = 2
    _rate_type = "falloff"
    _yaml = """
        equation: 2 OH (+ M) <=> H2O2 (+ M)  # Reaction 3
        type: falloff
        low-P-rate-constant: {A: 2.3e+12, b: -0.9, Ea: -1700.0 cal/mol}
        high-P-rate-constant: {A: 7.4e+10, b: -0.37, Ea: 0.0 cal/mol}
        Troe: {A: 0.7346, T3: 94.0, T1: 1756.0, T2: 5182.0}
        efficiencies: {AR: 0.7, H2: 2.0, H2O: 6.0}
        """
    _rc_units = ct.Units("m^3 / kmol / s")

    def eval_rate(self, rate):
        concm = self.soln.third_body_concentrations[self._index]
        return rate(self.soln.T, concm)


@pytest.fixture(scope='class')
def setup_lindemann_tests(request, setup_reaction_tests):
    param = request.cls._rate["low_P_rate_constant"]
    low = ct.ArrheniusRate(param["A"], param["b"], param["Ea"])
    param = request.cls._rate["high_P_rate_constant"]
    high = ct.ArrheniusRate(param["A"], param["b"], param["Ea"])
    request.cls._rate_obj = ct.LindemannRate(low=low, high=high, falloff_coeffs=[])

@pytest.mark.usefixtures("setup_lindemann_tests")
class TestLindemann(ReactionTests):
    # test Lindemann falloff reaction

    _rate_cls = ct.LindemannRate
    _equation = "2 OH (+ M) <=> H2O2 (+ M)"
    _rate = {
        "type": "falloff",
        "low_P_rate_constant": {"A": 2.3e+12, "b": -0.9, "Ea": -7112800.0},
        "high_P_rate_constant": {"A": 7.4e+10, "b": -0.37, "Ea": 0.0}
        }
    _3rd_body = ct.ThirdBody("(+M)", efficiencies={"AR": 0.7, "H2": 2.0, "H2O": 6.0})
    _index = 7
    _rate_type = "falloff"
    _yaml = """
        equation: 2 OH (+ M) <=> H2O2 (+ M)  # Reaction 8
        duplicate: true
        type: falloff
        low-P-rate-constant: {A: 2.3e+12, b: -0.9, Ea: -1700.0 cal/mol}
        high-P-rate-constant: {A: 7.4e+10, b: -0.37, Ea: 0.0 cal/mol}
        efficiencies: {AR: 0.7, H2: 2.0, H2O: 6.0}
        """
    _rc_units = ct.Units("m^3 / kmol / s")

    def eval_rate(self, rate):
        concm = self.soln.third_body_concentrations[self._index]
        return rate(self.soln.T, concm)


@pytest.fixture(scope='class')
def setup_chemically_activated_tests(request, setup_reaction_tests):
    param = request.cls._rate["low_P_rate_constant"]
    low = ct.ArrheniusRate(param["A"], param["b"], param["Ea"])
    param = request.cls._rate["high_P_rate_constant"]
    high = ct.ArrheniusRate(param["A"], param["b"], param["Ea"])
    request.cls._rate_obj = ct.LindemannRate(low=low, high=high, falloff_coeffs=[])
    request.cls._rate_obj.chemically_activated = True

@pytest.mark.usefixtures("setup_chemically_activated_tests")
class TestChemicallyActivated(ReactionTests):
    # test Chemically Activated falloff reaction

    _rate_cls = ct.LindemannRate
    _equation = "H2O + OH (+M) <=> HO2 + H2 (+M)"
    _rate = {
        "type": "chemically-activated",
        "low_P_rate_constant": {"A": 282.320078, "b": 1.46878, "Ea": -13684043.7508},
        "high_P_rate_constant": {"A": 5.88E-14, "b": 6.721, "Ea": -12644997.768}
        }
    _index = 10
    _rate_type = "chemically-activated"
    _yaml = """
        equation: H2O + OH (+M) <=> HO2 + H2 (+M)  # Reaction 11
        units: {length: cm, quantity: mol, activation-energy: cal/mol}
        type: chemically-activated
        low-P-rate-constant: [282320.078, 1.46878, -3270.56495]
        high-P-rate-constant: [5.88E-14, 6.721, -3022.227]
        """
    _rc_units = ct.Units("m^3 / kmol / s")

    def eval_rate(self, rate):
        concm = self.soln.third_body_concentrations[self._index]
        return rate(self.soln.T, concm)


@pytest.fixture(scope='class')
def setup_plog_tests(request, setup_reaction_tests):
    request.cls._rate_obj = ct.ReactionRate.from_dict(request.cls._rate)

@pytest.mark.usefixtures("setup_plog_tests")
class TestPlog(ReactionTests):
    # test Plog reaction

    _rate_cls = ct.PlogRate
    _rate_type = "pressure-dependent-Arrhenius"
    _equation = "H2 + O2 <=> 2 OH"
    _rate = {
        "type": "pressure-dependent-Arrhenius",
        "rate-constants":
             [{"P": 1013.25, "A": 1.2124e+16, "b": -0.5779, "Ea": 45491376.8},
              {"P": 101325., "A": 4.9108e+31, "b": -4.8507, "Ea": 103649395.2},
              {"P": 1013250., "A": 1.2866e+47, "b": -9.0246, "Ea": 166508556.0},
              {"P": 10132500., "A": 5.9632e+56, "b": -11.529, "Ea": 220076726.4}]}
    _index = 3
    _yaml = """
        equation: H2 + O2 <=> 2 OH
        type: pressure-dependent-Arrhenius
        rate-constants:
        - {P: 0.01 atm, A: 1.2124e+16, b: -0.5779, Ea: 1.08727e+04 cal/mol}
        - {P: 1.0 atm, A: 4.9108e+31, b: -4.8507, Ea: 2.47728e+04 cal/mol}
        - {P: 10.0 atm, A: 1.2866e+47, b: -9.0246, Ea: 3.97965e+04 cal/mol}
        - {P: 100.0 atm, A: 5.9632e+56, b: -11.529, Ea: 5.25996e+04 cal/mol}
        """
    _rc_units = ct.Units("m^3 / kmol / s")

    def eval_rate(self, rate):
        return rate(self.soln.T, self.soln.P)

    def check_rates(self, rates, other):
        # helper function used by deprecation tests
        assert len(rates) == len(other)
        for index, item in enumerate(rates):
            P, rate = item
            assert P == approx(other[index][0])
            assert (rate.pre_exponential_factor
                    == approx(other[index][1].pre_exponential_factor))
            assert (rate.temperature_exponent
                    == approx(other[index][1].temperature_exponent))
            assert rate.activation_energy == approx(other[index][1].activation_energy)

@pytest.mark.usefixtures("reaction_data")
class TestChebyshev(ReactionTests):
    # test Chebyshev reaction

    _rate_cls = ct.ChebyshevRate
    _rate_type = "Chebyshev"
    _equation = "HO2 <=> OH + O"
    _rate = {
        "type": "Chebyshev",
        "temperature-range": [290., 3000.],
        "pressure-range": [1000., 10000000.0],
        "data":
            [[8.2883, -1.1397, -0.12059, 0.016034],
             [1.9764, 1.0037, 7.2865e-03, -0.030432],
             [0.3177, 0.26889, 0.094806, -7.6385e-03]]}
    _rate_obj = ct.ChebyshevRate(
        temperature_range=(290., 3000.), pressure_range=(1000., 10000000.0),
        data=[[ 8.2883e+00, -1.1397e+00, -1.2059e-01,  1.6034e-02],
              [ 1.9764e+00,  1.0037e+00,  7.2865e-03, -3.0432e-02],
              [ 3.1770e-01,  2.6889e-01,  9.4806e-02, -7.6385e-03]])
    _index = 4
    _yaml = """
        equation: HO2 <=> OH + O
        type: Chebyshev
        temperature-range: [290.0, 3000.0]
        pressure-range: [9.869232667160128e-03 atm, 98.69232667160128 atm]
        data:
        - [8.2883, -1.1397, -0.12059, 0.016034]
        - [1.9764, 1.0037, 7.2865e-03, -0.030432]
        - [0.3177, 0.26889, 0.094806, -7.6385e-03]
        """
    _rc_units = ct.Units("1 / s")

    def eval_rate(self, rate):
        return rate(self.soln.T, self.soln.P)

@pytest.mark.usefixtures("reaction_data")
class TestCustom(ReactionTests):
    # test Custom reaction

    # probe O + H2 <=> H + OH
    _rate_cls = ct.CustomRate
    _equation = "H2 + O <=> H + OH"
    _rate = staticmethod(lambda T: 38.7 * T**2.7 * np.exp(-3150.15428/T))
    _rate_obj = ct.CustomRate(lambda T: 38.7 * T**2.7 * np.exp(-3150.15428/T))
    _index = 0
    _rate_type = "custom-rate-function"
    _yaml = None
    _rc_units = ct.Units("m^3 / kmol / s")

    def from_yaml(self):
        pytest.skip("Reactions with CustomRate do not support YAML")

    def test_roundtrip(self):
        pytest.skip("Reactions with CustomRate do not support roundtrip conversion")

    def test_raises_invalid_rate(self):
        # check exception for instantiation from keywords / invalid rate
        with pytest.raises(TypeError):
            self.from_rate(tuple())
        with pytest.raises(TypeError):
            self.from_rate("spam")

    def test_from_func1(self):
        # check instantiation from keywords / rate provided as func1
        f = ct.Func1(self._rate)
        rxn = self.from_rate(f)
        self.check_rxn(rxn)

    def test_rate_func(self):
        # check result of rate expression
        f = ct.Func1(self._rate)
        rate = ct.CustomRate(f)
        assert rate(self.soln.T) == approx(self.soln.forward_rate_constants[self._index])

    def test_custom_lambda(self):
        # check instantiation from keywords / rate provided as lambda function
        rxn = self.from_rate(lambda T: 38.7 * T**2.7 * np.exp(-3150.15428/T))
        self.check_rxn(rxn)

    def test_persistent(self):
        # ensure that temporary Python objects are buffered
        gas = ct.Solution(thermo=self.soln.thermo_model,
                         kinetics=self.soln.kinetics_model,
                         species=self.species, reactions=[])
        for i in range(5):
            gas.add_reaction(
                ct.Reaction(equation='H + OH <=> H2O', rate=ct.CustomRate(lambda T: T))
            )
            gas.add_reaction(ct.Reaction(equation='H + OH <=> H2O', rate=lambda T: T))
            def func(T):
                return T
            gas.add_reaction(ct.Reaction(equation='H + OH <=> H2O', rate=func))
        assert (gas.forward_rate_constants == gas.T).all()


class UserRate1Data(ct.ExtensibleRateData):
    def __init__(self):
        self.T = None

    def update(self, gas):
        T = gas.T
        if T != self.T:
            self.T = T
            return True
        else:
            return False


@ct.extension(name="user-rate-1", data=UserRate1Data)
class UserRate1(ct.ExtensibleRate):
    def __init__(self, *args, **kwargs):
        # Do default initialization before calling parent init since that init function
        # may call set_parameters and we don't want to overwrite those values
        self.A = np.nan
        self.eval_error = False
        super().__init__(*args, **kwargs)

    def set_parameters(self, params, units):
        self.A = params["A"]

    def get_parameters(self, params):
        params["A"] = self.A

    def validate(self, equation, soln):
        if np.isnan(self.A):
            raise ValueError("'A' is NaN")

    def eval(self, data):
        if self.eval_error:
            raise ValueError("Error evaluating rate")
        return self.A * data.T**2.7 * np.exp(-3150.15428/data.T)


@pytest.fixture(scope='function')
def setup_extensible_tests(request, reaction_data):
    request.cls._rate_obj = ct.ReactionRate.from_dict(request.cls._rate)

@pytest.mark.usefixtures("setup_extensible_tests")
class TestExtensible(ReactionTests):
    # test general functionality of ExtensibleRate
    _phase_def = """
    phases:
    - name: gas
      thermo: ideal-gas
      species: [{h2o2.yaml/species: [AR, O, H2, H, OH, O2, H2O, H2O2, HO2]}]
      kinetics: gas
      reactions: none
      state: {T: 300.0, P: 1 atm}
    """

    # probe O + H2 <=> H + OH
    _rate_cls = UserRate1
    _equation = "H2 + O <=> H + OH"
    _index = 0
    _rate_type = "user-rate-1"
    _rate = {
        "type": "user-rate-1",
        "A": 38.7
    }
    _yaml = """
        equation: H2 + O <=> H + OH
        type: user-rate-1
        A: 38.7
    """
    _rc_units = ct.Units("m^3 / kmol / s")

    def eval_rate(self, rate):
        gas = ct.Solution(yaml=self._phase_def)
        gas.TDY = self.soln.TDY
        gas.add_reaction(ct.Reaction(equation=self._equation, rate=rate))
        return gas.forward_rate_constants[0]

    def test_no_rate(self):
        # Slightly different from the base case since we normally check evaluation via
        # a Kinetics object, which will fail validation
        rxn = self.from_empty()
        with pytest.raises(ct.CanteraError, match="validate"):
            self.eval_rate(rxn.rate)

    def test_parameter_access(self):
        gas = ct.Solution(yaml=self._phase_def)
        R = ct.Reaction.from_yaml(self._yaml, gas)
        assert R.rate.A == 38.7

    def test_set_parameters_error(self):
        with pytest.raises(KeyError):
            # Instantiate with no A factor
            ct.ReactionRate.from_dict({"type": "user-rate-1"})

    def test_standalone_rate(self):
        R = ct.ReactionRate.from_dict({"type": "user-rate-1", "A": 101})
        assert R.type == "user-rate-1"

    def test_eval_error(self):
        # Instantiate with non-numeric A factor to cause an exception during evaluation
        R = ct.ReactionRate.from_dict({"type": "user-rate-1", "A": 12})
        R.eval_error = True
        with pytest.raises(ValueError):
            self.eval_rate(R)


@pytest.fixture(scope='function')
def setup_extensible2_tests(request):
    here = str(Path(__file__).parent)
    if here not in sys.path:
        sys.path.append(here)

@pytest.mark.usefixtures("setup_extensible2_tests")
class TestExtensible2:
    # Test handling of ExtensibleRate defined in a separate Python module

    _input_template = """
    extensions:
    - type: python
      name: {module}

    phases:
    - name: gas
      thermo: ideal-gas
      species: [{{h2o2.yaml/species: all}}]
      kinetics: gas
      reactions: none
      state: {{T: 300.0, P: 1 atm}}
    """

    def test_load_module(self):
        gas = ct.Solution("extensible-reactions.yaml", transport_model=None)

        for T in np.linspace(300, 3000, 10):
            gas.TP = T, None
            assert gas.forward_rate_constants[0] == approx(3.14 * T**2)

    def test_missing_module(self):
        with pytest.raises(ct.CanteraError, match="No module named 'fake_ext'"):
            ct.Solution(yaml=self._input_template.format(module="fake_ext"))

    def test_invalid_module(self):
        with pytest.raises(ct.CanteraError, match="SyntaxError"):
            ct.Solution(yaml=self._input_template.format(module="user_ext_invalid"))

    def test_memory_management(self):
        # Make sure objects are being correctly cleaned up and not stuck in
        # mixed Python/C++ ownership cycles
        import user_ext

        for _ in range(3):
            gc.collect()

        initialRate = user_ext.SquareRate.use_count[0]
        initialData = user_ext.SquareRateData.use_count[0]

        def run():
            gas = ct.Solution("extensible-reactions.yaml", transport_model=None)
            assert gas.forward_rate_constants[0] > 0
            assert user_ext.SquareRate.use_count[0] == initialRate + 1
            assert user_ext.SquareRateData.use_count[0] == initialData + 1

            standalone = ct.ReactionRate.from_dict({"type": "square-rate", "A": 101})
            assert user_ext.SquareRate.use_count[0] == initialRate + 2
            assert user_ext.SquareRateData.use_count[0] == initialData + 1

        run()

        # The number of instances for both classes should go back to its previous value
        # after deleting the Solution (may not be zero due to other Solution instances)
        # held by other test classes. Takes a few GC runs to clean up reference cycles
        for _ in range(3):
            gc.collect()
        assert user_ext.SquareRate.use_count[0] == initialRate
        assert user_ext.SquareRateData.use_count[0] == initialData

    def test_interface_rate(self):
        surf = ct.Interface("extensible-reactions.yaml", "surface")
        assert surf.n_reactions == 1
        T = 432.0
        surf.adjacent["gas"].TP = T, ct.one_atm
        assert surf.forward_rate_constants[0] == approx(1.3e14 * np.exp(-71.3 / T))
        input_data = surf.reaction(0).input_data
        assert input_data["type"] == "foo-rate"
        assert "rate-constant" not in input_data


@ct.extension(name="user-rate-2", data=UserRate1Data)
class UserRate2(ct.ExtensibleRate):
    def set_parameters(self, params, rc_units):
        self.A = params.convert_rate_coeff("A", rc_units)
        self.length = params.convert("L", "m")
        self.Ta = params.convert_activation_energy("Ea", "K")

    def get_parameters(self, params):
        params.set_quantity("A", self.A, self.conversion_units)
        params.set_quantity("L", self.length, "m")
        params.set_activation_energy("Ea", self.Ta, "K")

    def validate(self, equation, soln):
        if self.length < 0:
            raise ValueError(f"Negative length found in reaction {equation}")

    def eval(self, data):
        return self.A * (self.length / 2.0)**2 * np.exp(-self.Ta/data.T)

@pytest.fixture(scope='function')
def setup_extensible3_tests(request):
    request.cls.gas = ct.Solution('h2o2.yaml', transport_model=None)

@pytest.mark.usefixtures("setup_extensible3_tests")
class TestExtensible3:
    # Additional ExtensibleRate tests

    def test_explicit_units(self):
        rxn = """
        equation: H2 + OH = H2O + H
        type: user-rate-2
        A: 1000 cm^3/kmol/s
        L: 200 cm
        Ea: 1000
        """
        rxn = ct.Reaction.from_yaml(rxn, kinetics=self.gas)
        assert rxn.rate.length == 2
        assert rxn.rate.Ta == approx(1000 / ct.gas_constant)

    def test_explicit_unicode_units(self):
        rxn = """
        equation: H2 + OH = H2O + H
        type: user-rate-2
        A: 1000 cm³/kmol/s
        L: 200 cm
        Ea: 1000
        """
        rxn = ct.Reaction.from_yaml(rxn, kinetics=self.gas)
        assert rxn.rate.length == 2
        assert rxn.rate.Ta == approx(1000 / ct.gas_constant)

    def test_implicit_units(self):
        rxn = """
        equation: H2 + OH = H2O + H
        units: {length: cm}
        type: user-rate-2
        A: 1000
        L: 200
        Ea: 1000
        """
        rxn = ct.Reaction.from_yaml(rxn, kinetics=self.gas)
        assert rxn.rate.length == 2
        assert rxn.rate.Ta == approx(1000 / ct.gas_constant)

    def test_output_units(self):
        rxn = """
        equation: H2 + OH = H2O + H
        type: user-rate-2
        A: 1000
        L: 200
        Ea: 50
        """
        rxn = ct.Reaction.from_yaml(rxn, kinetics=self.gas)
        N = self.gas.n_reactions
        self.gas.add_reaction(rxn)

        self.gas.write_yaml(self.test_work_path / 'user-rate-units.yaml',
                            units={'length': 'mm', 'activation-energy': 'eV'})

        yml = load_yaml(self.test_work_path / 'user-rate-units.yaml')
        rxn = yml['reactions'][-1]
        assert rxn['type'] == 'user-rate-2'
        assert rxn['A'] == approx(1000 * 1000**3)
        assert rxn['L'] == approx(200 * 1000)
        assert rxn['Ea'] == approx(50 / ct.faraday)

    def test_validate_error(self):
        rxn = """
        equation: H2 + OH = H2O + H
        type: user-rate-2
        A: 1000
        L: -200
        Ea: 50
        """
        rxn = ct.Reaction.from_yaml(rxn, kinetics=self.gas)
        N = self.gas.n_reactions
        with pytest.raises(ct.CanteraError, match="Negative"):
            self.gas.add_reaction(rxn)

    def test_direct_instantiation(self):
        # Test creating an ExtensibleRate directly as a Python object rather than from
        # YAML input. Retrieving the reaction/rate from the Solution object should
        # return the original Python ReactionRate object.
        rate = UserRate2()
        rate.A = 200
        rate.length = 4
        rate.Ta = 500
        rxn = ct.Reaction(equation='H2 + OH = H2O + H', rate=rate)
        self.gas.add_reaction(rxn)

        kf = rate.A * (rate.length / 2.0)**2 * np.exp(-rate.Ta/self.gas.T)
        assert self.gas.forward_rate_constants[-1] == approx(kf)

        rxn2 = self.gas.reaction(self.gas.n_reactions - 1)
        assert id(rate) == id(rxn.rate) == id(rxn2.rate)

    def test_evaluation_via_slice(self):
        # ExtensibleRateData.update is always passed the original Solution object, even
        # when rates are evaluated using a slice, so the slice needs to keep it alive
        class WeakrefableSolution(ct.Solution):
            pass

        gas = WeakrefableSolution("h2o2.yaml", transport_model=None)
        rate = UserRate2()
        rate.A = 200
        rate.length = 4
        rate.Ta = 500
        gas.add_reaction(ct.Reaction(equation="H2 + OH = H2O + H", rate=rate))
        original = weakref.ref(gas)
        view = gas["H2", "OH"]

        def kf(T):
            return rate.A * (rate.length / 2.0)**2 * np.exp(-rate.Ta / T)

        assert view.forward_rate_constants[-1] == approx(kf(view.T))
        del gas
        gc.collect()
        assert original() is not None

        view.TP = 1200, ct.one_atm
        assert view.forward_rate_constants[-1] == approx(kf(1200))

    def test_interface_adjacent(self):
        # Phases adjacent to an interface automatically are initialized slightly
        # differently, warranting a separate test to make sure the Solution wrapper
        # is created correctly
        surf = ct.Interface('kineticsfromscratch.yaml', 'Pt_surf', transport_model=None)
        gas = surf.adjacent['ohmech']
        rxn = """
        equation: H2 + OH = H2O + H
        type: user-rate-2
        A: 1000
        L: 200
        Ea: 1000 K
        """
        rxn = ct.Reaction.from_yaml(rxn, kinetics=gas)
        gas.add_reaction(rxn)
        kf = 1000 * (200 / 2.0)**2 * np.exp(-1000/gas.T)
        assert gas.forward_rate_constants[-1] == approx(kf)


@pytest.fixture(scope='class')
def setup_interface_reaction_tests(request):
    request.cls.soln = ct.Interface("kineticsfromscratch.yaml", "Pt_surf", transport_model=None)
    request.cls.adj = [request.cls.soln.adjacent["ohmech"]]
    request.cls.gas = request.cls.adj[0]
    request.cls.species = request.cls.soln.species()
    request.cls.concentrations = request.cls.soln.concentrations
    if request.cls._rate_cls is not None:
        request.cls._rate_obj = request.cls._rate_cls(**request.cls._rate)
        if request.cls._coverage_deps:
            request.cls._rate_obj.coverage_dependencies = request.cls._coverage_deps

@pytest.fixture(scope='function')
def interface_reaction_data(request, setup_interface_reaction_tests):
    request.cls.soln.TP = 900, ct.one_atm
    gas = request.cls.adj[0]
    gas.X = "H2:0.05, H2O:0.01, O:1e-4, OH: 1e5, H:2e-5, O2:0.21, AR:0.79"
    gas.TP = 900, ct.one_atm

class InterfaceReactionTests(ReactionTests):
    # test suite for surface reaction expressions

    _value = np.nan # reference value
    _coverage_deps = None

    def finalize(self, rxn):
        rxn = super().finalize(rxn)
        return rxn

    def eval_rate(self, rate):
        rate.set_species(self.soln.species_names)
        rate.site_density = self.soln.site_density
        assert rate.site_density == self.soln.site_density
        if "Blowers-Masel" in self._rate_type:
            rate.delta_enthalpy = self.soln.delta_enthalpy[self._index]
        with pytest.warns(UserWarning, match="InterfaceData::update"):
            return rate(self.soln.T, self.soln.coverages)

    def check_rate(self, rate_obj):
        rate = self.eval_rate(rate_obj)
        assert self._value == approx(rate)
        assert self._value == approx(self.soln.forward_rate_constants[self._index])

    def from_rate(self, rate):
        if isinstance(rate, dict):
            pytest.skip("Detection of rate from dictionary is ambiguous")
        return self.finalize(super().from_rate(rate))

    def test_electrochemistry(self):
        rxn = self.from_yaml()
        sol2 = ct.Interface(thermo="ideal-surface", kinetics="surface",
                    species=self.species, reactions=[rxn], adjacent=self.adj)
        rate2 = sol2.reaction(0).rate
        assert not rate2.uses_electrochemistry
        assert np.isnan(rate2.beta)

@pytest.mark.usefixtures("interface_reaction_data")
class TestArrheniusInterfaceReaction(InterfaceReactionTests):
    # test interface reaction without coverages

    _equation = "H(S) + O(S) <=> OH(S) + PT(S)"
    _rate = {"A": 3.7e+20, "b": 0, "Ea": 1.15e7}
    _index = 0
    _rate_type = "interface-Arrhenius"
    _rate_cls = ct.InterfaceArrheniusRate
    _yaml = """
        equation: H(S) + O(S) <=> OH(S) + PT(S)
        rate-constant: {A: 3.7e+20, b: 0, Ea: 11500 J/mol}
        type: interface-Arrhenius
        """
    _rc_units = ct.Units("m^2 / kmol / s")
    _value = 7.9574172975288e+19

@pytest.mark.usefixtures("interface_reaction_data")
class TestArrheniusCoverageReaction(InterfaceReactionTests):
    # test interface reaction with coverages

    _equation = "2 O(S) => O2 + 2 PT(S)"
    _rate = {"A": 3.7e+20, "b": 0, "Ea": 213200000.}
    _index = 1
    _rate_type = "interface-Arrhenius"
    _rate_cls = ct.InterfaceArrheniusRate
    _coverage_deps = {"O(S)": {"a": 0.0, "m": 0.0, "E": -60000000.}}
    _yaml = """
        equation: 2 O(S) => O2 + 2 PT(S)
        rate-constant: {A: 3.7e+21, b: 0, Ea: 213200}
        coverage-dependencies:
          O(S): {a: 0.0, m: 0.0, E: -6.0e+04}
        units: {length: cm, quantity: mol, activation-energy: J/mol}
        type: interface-Arrhenius
        """
    _rc_units = ct.Units("m^2 / kmol / s")
    _value = 349029090.19755

@pytest.mark.usefixtures("interface_reaction_data")
class TestBMInterfaceReaction(InterfaceReactionTests):
    # test coverage-Blowers-Masel rate expressions with coverage dependency

    _equation = "2 H(S) => H2 + 2 PT(S)"
    _rate = {"A": 3.7e+20, "b": 0, "Ea0": 67400000.0, 'w': 1000000000.0}
    _index = 5
    _rate_type = "interface-Blowers-Masel"
    _rate_cls = ct.InterfaceBlowersMaselRate
    _yaml = """
        equation: 2 H(S) => H2 + 2 PT(S)
        rate-constant: {A: 3.7e+21, b: 0, Ea0: 67400, w: 1000000}
        units: {length: cm, quantity: mol, activation-energy: J/mol}
        type: interface-Blowers-Masel
        """
    _rc_units = ct.Units("m^2 / kmol / s")
    _value = 1.2891970390741e+14

@pytest.mark.usefixtures("interface_reaction_data")
class TestBMCoverageReaction(InterfaceReactionTests):
    # test coverage-Blowers-Masel rate expressions with coverage dependency

    _equation = "2 H(S) => H2 + 2 PT(S)"
    _rate = {"A": 3.7e+20, "b": 0, "Ea0": 67400000.0, 'w': 1000000000.0}
    _index = 6
    _coverage_deps = {"H(S)": {"a": 0.0, "m": 0.0, "E": -6000000.0}}
    _rate_type = "interface-Blowers-Masel"
    _rate_cls = ct.InterfaceBlowersMaselRate
    _yaml = """
        equation: 2 H(S) => H2 + 2 PT(S)
        rate-constant: {A: 3.7e+21, b: 0, Ea0: 67400, w: 1000000}
        coverage-dependencies:
          H(S): {a: 0.0, m: 0.0, E: -6000.0}
        units: {length: cm, quantity: mol, activation-energy: J/mol}
        type: interface-Blowers-Masel
        """
    _rc_units = ct.Units("m^2 / kmol / s")
    _value = 1.7068593925679e+14


@pytest.fixture(scope='function')
def stick_reaction_data(request, setup_interface_reaction_tests):
    weight = request.cls.gas[request.cls._sticking_species].molecular_weights[0]
    request.cls._rate_obj.sticking_species = request.cls._sticking_species
    request.cls._rate_obj.sticking_order = request.cls._sticking_order
    request.cls._rate_obj.sticking_weight = weight
    request.cls._rate_obj.motz_wise_correction = "Motz-Wise" in request.cls._yaml

class StickReactionTests(InterfaceReactionTests):
    # test suite for surface reaction expressions

    _sticking_species = None
    _sticking_order = None

    def finalize(self, rxn):
        rxn = super().finalize(rxn)
        weight = self.gas[self._sticking_species].molecular_weights[0]
        rxn.rate.sticking_species = self._sticking_species
        rxn.rate.sticking_order = self._sticking_order
        rxn.rate.sticking_weight = weight
        return rxn

    def from_rate(self, rate):
        rxn = super().from_rate(rate)
        rxn.rate.motz_wise_correction = "Motz-Wise" in self._yaml
        return rxn

    def from_parts(self):
        rxn = super().from_parts()
        rxn.rate.motz_wise_correction = "Motz-Wise" in self._yaml
        return rxn

    def test_sticking_coeffs(self):
        rxn = self.from_yaml()
        if "Motz-Wise" in self._yaml:
            assert rxn.rate.motz_wise_correction
        else:
            assert not rxn.rate.motz_wise_correction
        weight = self.gas.molecular_weights[self.gas.species_index(self._sticking_species)]
        assert rxn.rate.sticking_species == self._sticking_species
        assert rxn.rate.sticking_order == self._sticking_order
        assert rxn.rate.sticking_weight == approx(weight)

    def test_site_density(self):
        assert self.soln.site_density == self.soln.reaction(self._index).rate.site_density

    def test_rate_conversion_units(self):
        rxn = self.from_yaml()
        assert str(rxn.rate.conversion_units) == str(ct.Units('1'))

@pytest.mark.usefixtures("stick_reaction_data")
class TestArrheniusStickReaction(StickReactionTests):
    # test interface reaction without coverages

    _equation = "H + PT(S) => H(S)"
    _rate = {"A": 1., "b": 0, "Ea": 0.}
    _index = 2
    _rate_type = "sticking-Arrhenius"
    _rate_cls = ct.StickingArrheniusRate
    _sticking_species = "H"
    _sticking_order = 1.0
    _yaml = """
        equation: H + PT(S) => H(S)
        sticking-coefficient: {A: 1.0, b: 0, Ea: 0}
        units: {length: cm, quantity: mol, activation-energy: J/mol}
        type: sticking-Arrhenius
        """
    _rc_units = ct.Units("m^3 / kmol / s")
    _value = 401644856274.97

@pytest.mark.usefixtures("stick_reaction_data")
class TestArrheniusCovStickReaction(StickReactionTests):
    # test interface reaction with coverages

    _equation = "H2 + 2 PT(S) => 2 H(S)"
    _rate = {"A": 0.046, "b": 0, "Ea": 0.}
    _index = 3
    _rate_type = "sticking-Arrhenius"
    _rate_cls = ct.StickingArrheniusRate
    _coverage_deps = {"PT(S)": {"a": 0.0, "m": -1.0, "E": 0.}}
    _sticking_species = "H2"
    _sticking_order = 2.0
    _yaml = """
        equation: H2 + 2 PT(S) => 2 H(S)
        sticking-coefficient: {A: 0.046, b: 0, Ea: 0}
        coverage-dependencies:
          PT(S): {a: 0.0, m: -1.0, E: 0.0}
        units: {length: cm, quantity: mol, activation-energy: J/mol}
        type: sticking-Arrhenius
        """
    _rc_units = ct.Units("m^5 / kmol^2 / s")
    _value = 1.3792438668539e+19

@pytest.mark.usefixtures("stick_reaction_data")
class TestArrheniusMotzStickReaction(StickReactionTests):
    # test interface reaction with coverages

    _equation = "OH + PT(S) => OH(S)"
    _rate = {"A": 1., "b": 0, "Ea": 0.}
    _index = 4
    _rate_type = "sticking-Arrhenius"
    _rate_cls = ct.StickingArrheniusRate
    _sticking_species = "OH"
    _sticking_order = 1.0
    _yaml = """
        equation: OH + PT(S) => OH(S)
        sticking-coefficient: {A: 1.0, b: 0, Ea: 0}
        Motz-Wise: true
        units: {length: cm, quantity: mol, activation-energy: J/mol}
        type: sticking-Arrhenius
        """
    _rc_units = ct.Units("m^3 / kmol / s")
    _value = 195563866595.97

@pytest.mark.usefixtures("stick_reaction_data")
class TestBlowersMaselStickReaction(StickReactionTests):
    # test interface reaction with coverages

    _equation = "OH + PT(S) => OH(S)"
    _rate = {"A": 1., "b": 0, "Ea0": 0., "w": 100000}
    _index = 7
    _rate_type = "sticking-Blowers-Masel"
    _rate_cls = ct.StickingBlowersMaselRate
    _sticking_species = "OH"
    _sticking_order = 1.0
    _yaml = """
        equation: OH + PT(S) => OH(S)
        sticking-coefficient: {A: 1.0, b: 0, Ea0: 0, w: 100000}
        Motz-Wise: true
        units: {length: cm, quantity: mol, activation-energy: J/mol}
        type: sticking-Blowers-Masel
        """
    _rc_units = ct.Units("m^3 / kmol / s")
    _value = 195563866595.97


@pytest.fixture(scope='class')
def setup_electron_reaction_tests(request):
    request.cls.soln = ct.Solution("oxygen-plasma.yaml",
                                   "discretized-electron-energy-plasma",
                                   transport_model=None)
    request.cls.species = request.cls.soln.species()

@pytest.fixture(scope='function')
def electron_reaction_data(request, setup_electron_reaction_tests):
    request.cls.soln.X = "O2:1.0, E:1e-10"
    request.cls.soln.TP = 300, ct.one_atm
    request.cls.adj = []
    request.cls._rate_obj = ct.ReactionRate.from_dict(request.cls._rate)

@pytest.mark.usefixtures("electron_reaction_data")
class TestElectronCollisionPlasmaReaction(ReactionTests):
    # This test only test the data input and output but not evaluating the reaction
    # rate. The rate evaluation is tested in kineticsFromYaml.cpp because plasma
    # reaction rate is much complicated and depends on electron energy distribution
    # function.
    _rate_cls = ct.ElectronCollisionPlasmaRate
    _equation = "O2 + E <=> E + O2"
    _rate = {
        "equation": "O2 + E <=> E + O2",
        "type": "electron-collision-plasma",
        "kind": "effective",
        "energy-levels": [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0],
        "cross-sections": [0.0, 5.97e-20, 6.45e-20, 6.74e-20, 6.93e-20, 7.2e-20,
                          7.52e-20, 7.86e-20, 8.21e-20, 8.49e-20, 8.8e-20]
        }
    _index = 1
    _rate_type = "electron-collision-plasma"
    _yaml = """
        equation: O2 + E <=> E + O2
        type: electron-collision-plasma
        kind: effective
        energy-levels: [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]
        cross-sections: [0.0, 5.97e-20, 6.45e-20, 6.74e-20, 6.93e-20, 7.2e-20,
                        7.52e-20, 7.86e-20, 8.21e-20, 8.49e-20, 8.8e-20]
        """
    _phase_def = """
    phases:
    - name: gas
      thermo: plasma
      species: [{oxygen-plasma.yaml/species: [E]},
                {nasa_gas.yaml/species: [O2, O2-]}]
      kinetics: gas
      reactions: none
      electron-energy-distribution:
        type: discretized
        energy-levels: [0.0, 0.1, 1.0, 10.0]
        distribution: [0.0, 0.2, 0.7, 0.01]
        normalize: False
    """
    _rc_units = ct.Units("m^3 / kmol / s")

    def eval_rate(self, rate):
        gas = ct.Solution(yaml=self._phase_def)
        gas.TDY = self.soln.TDY
        gas.add_reaction(ct.Reaction(equation=self._equation, rate=rate))
        return gas.forward_rate_constants[0]

    @pytest.mark.skip("No rate is not supported")
    def test_no_rate(self):
        pass

    def test_roundtrip(self):
        # check round-trip instantiation via input_data
        rxn = self.from_rate(self._rate_obj)
        rate_input_data = dict(rxn.rate.input_data)
        rate_obj = rxn.rate.__class__(input_data=rate_input_data)
        rxn2 = self.from_rate(rate_obj)
        self.check_rxn(rxn2)


class TestElectronCollisionPlasmaRate:
    """Tests for electron collision rates and their coupling to the EEDF."""

    @staticmethod
    def _phase_yaml(*, extrapolation="none", reactions="none"):
        return textwrap.dedent(f"""\
            phases:
            - name: gas
              thermo: plasma
              species: [{{oxygen-plasma.yaml/species: [E]}},
                        {{nasa_gas.yaml/species: [O2, O2-]}}]
              kinetics: gas
              reactions: {reactions}
              cross-section-extrapolation: {extrapolation}
              electron-energy-distribution:
                type: discretized
                energy-levels: [0.0, 1.0, 3.0, 6.0]
                distribution: [0.9, 0.6, 0.25, 0.005]
                normalize: false
            """)

    def _collision_rate_phase(self, levels, sections, *, extrapolation="none"):
        """Create a fresh plasma with one electron-collision reaction."""
        gas = ct.Solution(yaml=self._phase_yaml(extrapolation=extrapolation))
        gas.TPX = 300, ct.one_atm, "O2:0.999999, E:1e-6"

        parameters = {
            "equation": "O2 + E => E + O2",
            "type": "electron-collision-plasma",
            "kind": "effective",
            "energy-levels": levels,
            "cross-sections": sections,
        }
        gas.add_reaction(ct.Reaction.from_dict(parameters, gas))
        return gas

    @staticmethod
    def _reference_collision_integral(eedf_levels, distribution,
                                      section_levels, cross_sections,
                                      sigma_shift=0.0, energy_shift=0.0):
        """Analytic integral of (E + shift) * F0(E) * sigma(E + shift).

        Both F0 and sigma are linearly interpolated. Integrate over the
        complete EEDF domain; outside its table, sigma is held constant at
        the nearest endpoint (the behavior of Cantera's linearInterp).
        """
        lower = eedf_levels[0]
        upper = eedf_levels[-1]
        if upper <= lower:
            return 0.0
        nodes = {lower, upper}
        nodes.update(x for x in eedf_levels if lower < x < upper)
        nodes.update(x - sigma_shift for x in section_levels
                     if lower < x - sigma_shift < upper)
        total = 0.0
        for a, b in zip(sorted(nodes)[:-1], sorted(nodes)[1:]):
            h = b - a
            fa, fb = np.interp([a, b], eedf_levels, distribution)
            sa, sb = np.interp([a + sigma_shift, b + sigma_shift],
                               section_levels, cross_sections)
            df, ds = (fb - fa) / h, (sb - sa) / h
            p0 = fa * sa
            p1 = fa * ds + df * sa
            p2 = df * ds
            total += ((a + energy_shift) *
                      (p0*h + p1*h*h/2 + p2*h**3/3)
                      + p0*h*h/2 + p1*h**3/3 + p2*h**4/4)
        return total

    def test_merged_rate_stencil_against_exact_integral(self):
        levels1 = [0.0, 1.0, 2.5, 4.0, 6.0]
        sections1 = [0.0, 0.3e-20, 2.2e-20, 0.5e-20, 0.1e-20]
        levels2 = [0.0, 0.4, 2.0, 3.5, 6.0]
        sections2 = [0.0, 1.1e-20, 1.6e-20, 0.2e-20, 0.3e-20]
        gas1 = self._collision_rate_phase(levels1, sections1)
        gas2 = self._collision_rate_phase(levels2, sections2)
        expected1 = self._reference_collision_integral(
            gas1.electron_energy_levels, gas1.electron_energy_distribution,
            levels1, sections1)
        expected2 = self._reference_collision_integral(
            gas2.electron_energy_levels, gas2.electron_energy_distribution,
            levels2, sections2)
        assert expected1 > 0 and expected2 > 0
        assert gas1.forward_rate_constants[0] / gas2.forward_rate_constants[0] == approx(
            expected1 / expected2, rel=1e-9)

    def test_rate_integration_constant_extrapolation(self):
        levels1 = [1.0, 2.0, 3.0]
        sections1 = [2e-20, 3e-20, 1e-20]
        levels2 = [0.0, 2.0, 6.0]
        sections2 = [1e-20, 2e-20, 1e-20]
        gas1 = self._collision_rate_phase(levels1, sections1)
        gas2 = self._collision_rate_phase(levels2, sections2)
        i1 = self._reference_collision_integral(
            gas1.electron_energy_levels, gas1.electron_energy_distribution,
            levels1, sections1)
        i2 = self._reference_collision_integral(
            gas2.electron_energy_levels, gas2.electron_energy_distribution,
            levels2, sections2)
        assert gas1.forward_rate_constants[0] / gas2.forward_rate_constants[0] == approx(
            i1 / i2, rel=1e-9)

    def test_rate_updates_when_electron_distribution_changes(self):
        levels = [0.0, 0.6, 1.5, 3.5, 6.0]
        sections = [0.0, 1e-20, 3e-20, 2e-20, 1e-20]
        gas = self._collision_rate_phase(levels, sections)
        old_integral = self._reference_collision_integral(
            gas.electron_energy_levels, gas.electron_energy_distribution,
            levels, sections)
        old_rate = gas.forward_rate_constants[0]
        gas.set_discretized_electron_energy_distribution(
            [0.0, 1.0, 3.0, 6.0], [0.1, 0.2, 0.7, 0.004])
        new_integral = self._reference_collision_integral(
            gas.electron_energy_levels, gas.electron_energy_distribution,
            levels, sections)
        new_rate = gas.forward_rate_constants[0]
        assert new_rate / old_rate == approx(new_integral / old_integral,
                                             rel=1e-9)

    def test_rate_updates_when_electron_energy_grid_changes(self):
        levels = [0.0, 1.2, 2.7, 4.1, 6.0]
        sections = [0.0, 1e-20, 3e-20, 2e-20, 1e-20]
        gas = self._collision_rate_phase(levels, sections)
        old_integral = self._reference_collision_integral(
            gas.electron_energy_levels, gas.electron_energy_distribution,
            levels, sections)
        old_rate = gas.forward_rate_constants[0]
        gas.set_discretized_electron_energy_distribution(
            [0.0, 0.7, 1.5, 3.0, 5.0, 6.0],
            [0.9, 0.7, 0.5, 0.2, 0.1, 0.005])
        new_integral = self._reference_collision_integral(
            gas.electron_energy_levels, gas.electron_energy_distribution,
            levels, sections)
        new_rate = gas.forward_rate_constants[0]
        assert new_rate / old_rate == approx(new_integral / old_integral,
                                             rel=1e-9)

    def test_rate_threshold_metadata_is_preserved(self):
        rate_data = {
            "equation": "O2 + E <=> E + O2",
            "type": "electron-collision-plasma",
            "kind": "ionization",
            "threshold": 15.8,
            "product": "O2^+",
            "energy-levels": [15.8, 16.0, 17.0],
            "cross-sections": [0.0, 2.02e-22, 1.34e-21],
        }
        rate = ct.ReactionRate.from_dict(rate_data)
        assert rate.input_data["kind"] == "ionization"
        assert rate.input_data["product"] == "O2^+"
        assert rate.input_data["threshold"] == approx(15.8)
        assert rate.energy_levels == approx(rate_data["energy-levels"])

    @pytest.mark.parametrize("levels, sections, error", [
        ([0.0], [1e-20], "at least two energy levels"),
        ([0.0, 0.0], [1e-20, 1e-20], "strictly increasing"),
        ([-1.0, 1.0], [1e-20, 2e-20], "Energy levels must be finite and non-negative"),
        ([0.0, 1.0], [-1e-20, 2e-20], "Cross sections must be finite and non-negative"),
    ])
    def test_invalid_rate_cross_section_tables(self, levels, sections, error):
        data = {
            "equation": "O2 + E <=> E + O2",
            "type": "electron-collision-plasma",
            "kind": "effective",
            "energy-levels": levels,
            "cross-sections": sections,
        }
        with pytest.raises(ct.CanteraError, match=error):
            ct.ReactionRate.from_dict(data)

    def test_reverse_superelastic_uses_shifted_cross_section_grid(self):
        gas = ct.Solution(yaml=self._phase_yaml())
        state = ct.Species.from_dict({
            "name": "O2_excited",
            "composition": {"O": 2},
            "thermo": {
                "model": "constant-cp",
                "T0": "300 K",
                "cp0": "20.786 J/mol/K",
            },
        })
        gas.add_species(state)
        gas.TPX = 300, ct.one_atm, "O2:0.9, O2_excited:0.099999, E:1e-6"
        levels = [1.5, 2.0, 2.7, 4.2, 6.0]
        sections = [0.0, 0.7e-20, 2.1e-20, 1.1e-20, 0.3e-20]
        params = {
            "equation": "O2 + E <=> O2_excited + E",
            "type": "electron-collision-plasma", "kind": "excitation",
            "threshold": 1.5, "energy-levels": levels,
            "cross-sections": sections,
        }
        gas.add_reaction(ct.Reaction.from_dict(params, gas))

        # modifyRateConstants() adjusts the reverse *rate of progress*, not
        # reverse_rate_constants (which uses the thermodynamic equilibrium constant).
        c = gas.concentrations
        ce = c[gas.species_index("E")]
        kf = gas.forward_rates_of_progress[0] / (c[gas.species_index("O2")] * ce)
        kr = gas.reverse_rates_of_progress[0] / (c[gas.species_index("O2_excited")] * ce)
        fwd = self._reference_collision_integral(
            gas.electron_energy_levels, gas.electron_energy_distribution,
            levels, sections)
        rev = self._reference_collision_integral(
            gas.electron_energy_levels, gas.electron_energy_distribution,
            levels, sections, sigma_shift=1.5, energy_shift=1.5)
        assert kf > 0 and kr > 0
        assert kr / kf == approx(rev / fwd, rel=1e-9)

    def test_inferred_excitation_threshold_normalizes_table(self):
        # The threshold is the last zero before the first nonzero value.
        params = {"type": "electron-collision-plasma", "kind": "excitation",
                  "product": "O2(v1)",
                  "energy-levels": [0.0, 1.0, 2.0, 3.0],
                  "cross-sections": [0.0, 0.0, 2e-21, 3e-21]}
        rate = ct.ReactionRate.from_dict(params)
        assert rate.input_data["threshold"] == approx(1.0)
        assert rate.energy_levels == approx([1.0, 2.0, 3.0])
        assert rate.cross_sections == approx([0.0, 2e-21, 3e-21])

    def test_explicit_threshold_removes_subthreshold_measurements(self):
        params = {"type": "electron-collision-plasma", "kind": "ionization",
                  "threshold": 2.0, "energy-levels": [0.0, 1.0, 2.0, 3.0],
                  "cross-sections": [9e-22, 8e-22, 7e-22, 6e-22]}
        rate = ct.ReactionRate.from_dict(params)
        assert rate.input_data["threshold"] == approx(2.0)
        assert rate.energy_levels == approx([2.0, 3.0])
        assert rate.cross_sections == approx([0.0, 6e-22])

    def test_explicit_zero_threshold_is_not_reinferred(self):
        params = {"type": "electron-collision-plasma", "kind": "excitation",
                  "threshold": 0.0, "energy-levels": [0.0, 1.0, 2.0],
                  "cross-sections": [0.0, 0.0, 3e-21]}
        rate = ct.ReactionRate.from_dict(params)
        assert rate.input_data["threshold"] == approx(0.0)
        assert rate.energy_levels == approx([0.0, 1.0, 2.0])
        assert rate.cross_sections == approx([0.0, 0.0, 3e-21])
        restored = ct.ReactionRate.from_dict(rate.input_data)
        assert restored.input_data["threshold"] == approx(0.0)
        assert restored.energy_levels == approx(rate.energy_levels)

    def test_logarithmic_high_energy_tail_matches_exact_stencil(self):
        # The phase-level 'all' policy adds knots at 1.5x intervals. The
        # resulting rate integral must follow those knots, not extrapolate a
        # constant section beyond the original last measured energy.
        sections = [0.0, 1e-20, 2e-20]
        levels = [0.0, 1.0, 2.0]
        baseline = self._collision_rate_phase(
            levels, sections, extrapolation="none")
        extended = self._collision_rate_phase(
            levels, sections, extrapolation="all")
        rate = extended.reaction(0).rate
        actual_levels = list(rate.energy_levels)
        actual_sections = list(rate.cross_sections)
        assert len(actual_levels) > len(levels)
        assert actual_levels[:3] == approx(levels)
        assert actual_sections[:3] == approx(sections)
        assert actual_levels[3] == approx(3.0)
        assert actual_sections[3] == approx(
            2e-20 * (2.0 / 3.0) * (1.0 + np.log(3.0 / 2.0)))
        assert actual_levels[-1] > 1e4
        expected_baseline = self._reference_collision_integral(
            baseline.electron_energy_levels, baseline.electron_energy_distribution,
            levels, sections)
        expected_tail = self._reference_collision_integral(
            extended.electron_energy_levels, extended.electron_energy_distribution,
            actual_levels, actual_sections)
        assert extended.forward_rate_constants[0] / baseline.forward_rate_constants[0] == approx(
            expected_tail / expected_baseline, rel=1e-9)

    def test_reloading_modified_collision_updates_kinetics_and_plasma(self):
        # Kinetics::modifyReaction does not support electron-collision-plasma;
        # changing a detached Python Reaction does not modify the Solution.
        # Instead, reload revised data and verify both Kinetics and PlasmaPhase.
        from ruamel.yaml import YAML
        from io import StringIO
        stream = YAML(typ="safe").load(self._phase_yaml(reactions="all"))
        entry = {"equation": "O2 + E => E + O2",
                 "type": "electron-collision-plasma", "kind": "effective",
                 "product": "O2", "energy-levels": [0.0, 1.0, 3.0, 6.0],
                 "cross-sections": [2e-20, 3e-20, 2e-20, 1e-20]}
        stream["electron-collisions"] = [entry]
        yaml_out = StringIO()
        YAML().dump(stream, yaml_out)
        gas = ct.Solution(yaml=yaml_out.getvalue(), name="gas", transport_model=None)
        gas.TPX = 300, ct.one_atm, "O2:0.999999, E:1e-6"
        old_rate = gas.forward_rate_constants[0]
        old_loss = gas.elastic_power_loss
        new_entry = dict(entry)
        new_entry["cross-sections"] = [x * 2.0 for x in entry["cross-sections"]]
        # Replacing a rate on a registered Reaction must fail atomically,
        # without leaving the Kinetics evaluator and PlasmaPhase desynchronized.
        replacement_rate = ct.ReactionRate.from_dict(new_entry)
        with pytest.raises(ct.CanteraError, match="not supported"):
            gas.reaction(0).rate = replacement_rate
        assert gas.forward_rate_constants[0] == approx(old_rate, rel=1e-9)
        assert gas.elastic_power_loss == approx(old_loss, rel=1e-9)
        assert gas.reaction(0).rate.cross_sections == approx(
            entry["cross-sections"])

        # Detached reactions can be modified before registration, but
        # modify_reaction must reject registered electron collisions.
        rxn = ct.Reaction.from_dict(entry, gas)
        rxn.rate = replacement_rate
        with pytest.raises(ct.CanteraError, match="not supported"):
            gas.modify_reaction(0, rxn)
        assert gas.forward_rate_constants[0] == approx(old_rate, rel=1e-9)
        assert gas.elastic_power_loss == approx(old_loss, rel=1e-9)

        stream["electron-collisions"] = [new_entry]
        updated_yaml = StringIO()
        YAML().dump(stream, updated_yaml)
        updated = ct.Solution(yaml=updated_yaml.getvalue(), name="gas",
                              transport_model=None)
        updated.TPX = 300, ct.one_atm, "O2:0.999999, E:1e-6"
        assert updated.forward_rate_constants[0] == approx(2.0 * old_rate, rel=1e-9)
        assert updated.elastic_power_loss == approx(2.0 * old_loss, rel=1e-9)


class TestSpectatorSpecies:
    """Spectator species appearing on both sides must not become third bodies."""

    @staticmethod
    def _load_yaml_roundtrip(rxn, interface=False):
        from collections.abc import Mapping
        from io import StringIO
        from ruamel.yaml import YAML

        def to_plain(obj):
            if isinstance(obj, Mapping):
                return {k: to_plain(v) for k, v in obj.items()}
            if isinstance(obj, (list, tuple)):
                return [to_plain(v) for v in obj]
            return obj

        species = sorted(set(rxn.reactants) | set(rxn.products))
        rxn_dict = to_plain(dict(rxn.input_data))
        is_sticking = "sticking-coefficient" in rxn_dict
        needs_h2 = ("D" in species) or ("X" in species)
        if interface and (is_sticking or needs_h2):
            gas_species = [s for s in species if s in ("A", "C", "D", "X")]
        else:
            gas_species = []
        surf_species = [s for s in species if s not in gas_species]
        spec_defs = [
            {
                "name": s,
                "composition": {"H": 2 if (s == "A" and needs_h2) else 1},
                "thermo": {"model": "constant-cp", "h0": 0.0, "s0": 0.0, "cp0": 1000.0},
            }
            for s in species
        ]
        phase = {
            "name": "surf" if interface else "gas",
            "thermo": "ideal-surface" if interface else "ideal-gas",
            "species": surf_species if interface else species,
            "kinetics": "surface" if interface else "gas",
            "reactions": "all",
        }
        if interface:
            phase["site-density"] = 1e-9
        phases = [phase]
        if gas_species:
            phases.insert(0, {
                "name": "gas",
                "thermo": "ideal-gas",
                "species": gas_species,
                "kinetics": "gas",
                "reactions": "none",
            })

        buf = StringIO()
        YAML().dump(
            {
                "phases": phases,
                "species": spec_defs,
                "reactions": [rxn_dict],
            },
            buf,
        )
        yaml_str = buf.getvalue()
        if gas_species:
            gas = ct.Solution(yaml=yaml_str, name="gas")
            return ct.Interface(yaml=yaml_str, name="surf", adjacent=[gas]).reaction(0)
        if interface:
            return ct.Interface(yaml=yaml_str, name="surf").reaction(0)
        return ct.Solution(yaml=yaml_str, name="gas").reaction(0)

    @pytest.mark.parametrize("rate_factory, expected_type, interface", [
        (lambda: ct.ArrheniusRate(1e13, 0, 0), "Arrhenius", False),
        (lambda: ct.BlowersMaselRate(1e13, 0, 1e4, 1e5), "Blowers-Masel", False),
        (lambda: ct.InterfaceArrheniusRate(1e13, 0, 0), "interface-Arrhenius", True),
        (lambda: ct.StickingArrheniusRate(0.1, 0, 0), "sticking-Arrhenius", True),
        (
            lambda: ct.InterfaceBlowersMaselRate(1e13, 0, 1e4, 1e5),
            "interface-Blowers-Masel",
            True,
        ),
    ])
    @pytest.mark.parametrize("reactants, products", [
        ({"A": 1, "B": 1}, {"C": 1, "B": 1}),
        ({"A": 1, "B": 2}, {"C": 1, "B": 2}),
        ({"A": 1, "B": 2}, {"C": 1, "B": 1}),
        ({"A": 0.5, "B": 1}, {"C": 0.5, "B": 1}),
        ({"A": 1, "B": 1}, {"C": 1, "D": 1, "B": 1}),
    ])
    def test_dict_form_preserves_spectator(self, rate_factory, expected_type, interface,
                                           reactants, products):
        rxn = ct.Reaction(reactants=reactants, products=products, rate=rate_factory())
        assert rxn.reaction_type == expected_type
        assert rxn.third_body is None
        assert "efficiencies" not in rxn.input_data
        assert dict(rxn.reactants) == reactants
        assert dict(rxn.products) == products

        if (
            expected_type in ("Arrhenius", "interface-Arrhenius", "sticking-Arrhenius")
            and reactants["B"] == products["B"]
        ):
            reloaded = self._load_yaml_roundtrip(rxn, interface=interface)
            assert reloaded.reaction_type == expected_type
            assert reloaded.third_body is None
            assert dict(reloaded.reactants) == reactants
            assert dict(reloaded.products) == products

    def test_dict_form_gas_2_and_3_serializes_elementary(self):
        rxn = ct.Reaction(
            reactants={"A": 1, "B": 1},
            products={"C": 1, "D": 1, "B": 1},
            rate=ct.ArrheniusRate(1e13, 0, 0),
        )
        assert rxn.input_data["type"] == "elementary"
        reloaded = self._load_yaml_roundtrip(rxn, interface=False)
        assert reloaded.reaction_type == "Arrhenius"
        assert reloaded.third_body is None

    @pytest.mark.parametrize("rate_factory, expected_type", [
        (lambda: ct.InterfaceArrheniusRate(1e13, 0, 0), "interface-Arrhenius"),
        (lambda: ct.StickingArrheniusRate(0.1, 0, 0), "sticking-Arrhenius"),
        (
            lambda: ct.InterfaceBlowersMaselRate(1e13, 0, 1e4, 1e5),
            "interface-Blowers-Masel",
        ),
        (
            lambda: ct.StickingBlowersMaselRate(0.1, 0, 1e4, 1e5),
            "sticking-Blowers-Masel",
        ),
    ])
    @pytest.mark.parametrize("equation, reactants, products", [
        ("A + B <=> C + D + B", {"A": 1, "B": 1}, {"C": 1, "D": 1, "B": 1}),
        ("A + B <=> 2 X + B", {"A": 1, "B": 1}, {"X": 2, "B": 1}),
    ])
    def test_equation_form_interface_skips_third_body(self, rate_factory, expected_type,
                                                      equation, reactants, products):
        rxn = ct.Reaction(equation=equation, rate=rate_factory())
        assert rxn.reaction_type == expected_type
        assert rxn.third_body is None
        assert "efficiencies" not in rxn.input_data
        assert dict(rxn.reactants) == reactants
        assert dict(rxn.products) == products

        if expected_type in ("interface-Arrhenius", "sticking-Arrhenius"):
            reloaded = self._load_yaml_roundtrip(rxn, interface=True)
            assert reloaded.reaction_type == expected_type
            assert reloaded.third_body is None

    def test_valid_third_body_unchanged(self):
        rxn_eq = ct.Reaction(equation="2 O + H2O <=> O2 + H2O",
                             rate=ct.ArrheniusRate(1.2e11, -1.0, 0.0))
        assert rxn_eq.reaction_type == "three-body-Arrhenius"
        assert rxn_eq.third_body_name == "H2O"

        rxn_dict = ct.Reaction(reactants={"O": 2}, products={"O2": 1},
                               rate=ct.ArrheniusRate(1.2e11, -1.0, 0.0),
                               third_body=ct.ThirdBody("H2O"))
        assert rxn_dict.reaction_type == "three-body-Arrhenius"
        assert rxn_dict.third_body_name == "H2O"
