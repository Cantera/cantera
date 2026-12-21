# This file is part of Cantera. See License.txt in the top-level directory or
# at https://cantera.org/license.txt for license and copyright information.

# distutils: language = c++
# cython: language_level=3
# pyright: reportMissingImports=false, reportAttributeAccessIssue=false
# pyright: reportUndefinedVariable=false, reportUnboundVariable=false
# pyright: reportInvalidTypeArguments=false, reportAssignmentType=false
# pyright: reportIndexIssue=false, reportInvalidTypeForm=false

import warnings
import weakref as _weakref
import numbers as _numbers
from pathlib import Path as _Path
from collections.abc import Sequence as _Sequence
from typing import Any as _Any, Literal as _Literal, TypeAlias as _TypeAlias, \
    TypedDict as _TypedDict, overload as _overload, TYPE_CHECKING
from typing_extensions import Required as _Required

import numpy as np

import cython
from cython.cimports.cantera._utils import PythonOperationKind, enter_operation, leave_operation
import cython.cimports.numpy as cnp  # Required: triggers import_array() for numpy C-API

from cython.cimports.cantera.speciesthermo import SpeciesThermo, wrapSpeciesThermo
from cython.cimports.cantera.transport import GasTransportData
from cython.cimports.cantera._utils import (
    stringify, pystr, comp_map, comp_map_to_dict,
    anymap_to_py, py_to_anymap,
    AnyMapFromYamlString, AnyMapFromYamlFile, parseCompString)
from ._utils import CanteraError
from cython.cimports.cantera.units import Units
from cython.cimports.cantera.kinetics import CxxKinetics
from .solutionbase import _SolutionBase
from .speciesthermo import _SpeciesThermoInput
from .transport import _GasTransportInput

from ._types import (
    Array as _Array, ArrayLike as _ArrayLike, Basis as _Basis,
    CompositionLike as _CompositionLike, CompositionVariable as _CompositionVariable,
    EquilibriumSolver as _EquilibriumSolver,
    FullState as _FullState, LogLevel as _LogLevel,
    OptionalFloat as _OptionalFloat, PropertyPair as _PropertyPair,
    State2Setter as _State2Setter, StateSetter as _StateSetter,
    StateVariable as _StateVariable)

if TYPE_CHECKING:
    from .composite import Solution as _Solution
    from .reaction import Reaction as _Reaction

# Alias to prevent Cython from rejecting numpy.str_ or other types derived from str
# for functions that should allow any string-like type
_Str: _TypeAlias = str

# Avoid fixed options unless we can find a way to support custom extensions:
# _ThermoType: TypeAlias = Literal[
#     "Debye-Huckel",
#     "HMW-electrolyte",
#     "Margules",
#     "MixtureFugacity",
#     "Peng-Robinson",
#     "Phase",
#     "Redlich-Kister",
#     "Redlich-Kwong",
#     "SingleSpecies",
#     "none",
#     "binary-solution-tabulated",
#     "coverage-dependent-surface",
#     "edge",
#     "electron-cloud",
#     "fixed-stoichiometry",
#     "ideal-condensed",
#     "ideal-gas",
#     "ideal-molal-solution",
#     "ideal-solution-VPSS",
#     "ideal-surface",
#     "liquid-water-IAPWS95",
#     "plasma",
#     "pure-fluid",
# ]
_ThermoType: _TypeAlias = str

# _PhaseOfMatter: TypeAlias = Literal[
#     "gas",
#     "liquid",
#     "solid",
#     "supercritical",
#     "unstable-liquid",
#     "unstable-gas",
#     "liquid-gas-mix",
#     "unspecified",
# ]
_PhaseOfMatter: _TypeAlias = str

_QuadratureMethod: _TypeAlias = _Literal["simpson", "trapezoidal"]

# Type alias relaxes Cython's strict checking and allows any type of sequence
_TPQSetter: _TypeAlias = tuple[float | None, float | None, float | None]

_SpeciesInput = _TypedDict(
    "_SpeciesInput",
    {
        "name": _Required[str],
        "composition": _Required[dict[str, float]],
        "thermo": _SpeciesThermoInput,
        "transport": _GasTransportInput,
        "equation-of-state": dict[str, _Any],
        "critical-parameters": dict[str, float],
        "Debye-Huckel": dict[str, float],
    },
    total=False,
)

mass_basis = cython.declare(cython.int, 0)
molar_basis = cython.declare(cython.int, 1)

# ctypedef pointers — used with dynamic_cast
CxxPlasmaPhasePtr = cython.typedef(cython.pointer(CxxPlasmaPhase))
CxxSurfPhasePtr = cython.typedef(cython.pointer(CxxSurfPhase))


class ThermoModelMethodError(Exception):
    """Exception raised for an invalid method used by a thermo model

    :param thermo_model:
        The thermo model used by class `ThermoPhase`

    """

    def __init__(self, thermo_model: str) -> None:
        self.thermo_model = thermo_model
        super().__init__(f"This method is invalid for {self.thermo_model}")


@cython.cclass
class Species:
    """
    A class which stores data about a single chemical species that may be
    needed to add it to a `Solution` or `Interface` object (and to the
    underlying `ThermoPhase` and `Transport` objects).

    :param name:
        A string giving the name of the species, such as ``'CH4'``
    :param composition:
        The elemental composition of the species, given either as a dict or a
        composition string, such as ``{'C':1, 'H':4}`` or ``'C:1, H:4'``.
    :param charge:
        The electrical charge, in units of the elementary charge. Default 0.0.
    :param size:
        The effective size [m] of the species. Default 1.0.
    :param init:
        Used internally when wrapping :ct:`Species` objects returned from C++

    Example: creating an ideal gas phase with a single species::

        ch4 = ct.Species('CH4', 'C:1, H:4')
        ch4.thermo = ct.ConstantCp(300, 1000, 101325,
                                   (300, -7.453347e7, 1.865912e5, 3.576053e4))
        tran = ct.GasTransportData()
        tran.set_customary_units('nonlinear', 3.75, 141.40, 0.0, 2.60, 13.00)
        ch4.transport = tran
        gas = ct.Solution(thermo='ideal-gas', species=[ch4])

    The static methods `list_from_file` and `list_from_yaml` can be used to create
    `Species` objects from existing definitions in the YAML format. Either of the
    following will produce a list of 53 `Species` objects containing the species defined
    in the GRI 3.0 mechanism::

        S = ct.Species.list_from_file("gri30.yaml")

        import pathlib
        S = ct.Species.list_from_yaml(
            pathlib.Path('path/to/gri30.yaml').read_text(),
            section='species')

    """
    def __cinit__(self, *args, init=True, **kwargs):
        if init:
            self._species = make_shared[CxxSpecies]()
            self.species = self._species.get()

    def __init__(
        self,
        name: str | None = None,
        composition: _CompositionLike | None = None,
        charge: _OptionalFloat = None,
        size: _OptionalFloat = None,
        *args: _Any,
        init: bool = True,
        **kwargs: _Any,
    ) -> None:
        if not init:
            return

        if name is not None:
            self.species.name = stringify(name)

        if composition is not None:
            self.species.composition = comp_map(composition)

        if charge is not None:
            self.species.charge = charge

        if size is not None:
            self.species.size = size

    @cython.cfunc
    def _assign(self, other: shared_ptr[CxxSpecies]):
        self._species = other
        self.species = self._species.get()

    @staticmethod
    def from_yaml(text: _Str) -> Species:
        """
        Create a `Species` object from its YAML string representation.
        """
        cxx_species = CxxNewSpecies(AnyMapFromYamlString(stringify(text)))
        species = Species(init=False)
        species._assign(cxx_species)
        return species

    @staticmethod
    def from_dict(data: _SpeciesInput) -> Species:
        """
        Create a `Species` object from a dictionary corresponding to its YAML
        representation.

        :param data:
            A dictionary corresponding to the YAML representation.
        """
        any_map: CxxAnyMap = py_to_anymap(data)
        cxx_species = CxxNewSpecies(any_map)
        species = Species(init=False)
        species._assign(cxx_species)
        return species

    @staticmethod
    def list_from_file(filename: _Str, section: _Str = "species") -> list[Species]:
        """
        Create a list of Species objects from all of the species defined in the section
        ``section`` of a YAML file. Directories on Cantera's input file path will be
        searched for the specified file.
        """
        root = AnyMapFromYamlFile(stringify(filename))
        species = []
        for a in CxxGetSpecies(root[stringify(section)]):
            b = Species(init=False)
            b._assign(a)
            species.append(b)
        return species

    @staticmethod
    def list_from_yaml(text: _Str, section: _Str | None = None) -> list[Species]:
        """
        Create a list of Species objects from all the species defined in a YAML
        string. If ``text`` is a YAML mapping, the ``section`` name of the list
        to be read must be specified. If ``text`` is a YAML list, no ``section``
        name should be supplied.
        """
        root = AnyMapFromYamlString(stringify(text))

        # ``items`` is the pseudo-key used to access a list when it is at the
        # top level of a YAML document
        cxx_species = CxxGetSpecies(root[stringify(section or "items")])
        species = []
        for a in cxx_species:
            b = Species(init=False)
            b._assign(a)
            species.append(b)
        return species

    @property
    def name(self) -> str:
        """ The name of the species. """
        return pystr(self.species.name)

    @property
    def composition(self) -> dict[str, float]:
        """
        A dict containing the elemental composition of the species. Keys are
        element names; values are the corresponding atomicities.
        """
        return comp_map_to_dict(self.species.composition)

    @property
    def charge(self) -> float:
        """
        The electrical charge on the species, in units of the elementary charge.
        """
        return self.species.charge

    @property
    def size(self) -> float:
        """ The effective size [m] of the species. """
        return self.species.size

    @property
    def molecular_weight(self) -> float:
        """The molecular weight [amu] of the species.

        .. versionadded:: 3.0
        """
        return self.species.molecularWeight()

    @property
    def thermo(self) -> SpeciesThermo:
        """
        Get/Set the species reference-state thermodynamic data, as an instance
        of class `SpeciesThermo`.
        """
        if self.species.thermo.get() != cython.NULL:
            return wrapSpeciesThermo(self.species.thermo)
        else:
            return None

    @thermo.setter
    def thermo(self, spthermo: SpeciesThermo) -> None:
        self.species.thermo = spthermo._spthermo

    @property
    def transport(self) -> GasTransportData:
        """
        Get/Set the species transport parameters, as an instance of class
        `GasTransportData`.
        """
        if self.species.transport.get() != cython.NULL:
            data = GasTransportData(init=False)
            data._assign(self.species.transport)
            return data
        else:
            return None

    @transport.setter
    def transport(self, tran: GasTransportData) -> None:
        self.species.transport = tran._data

    @property
    def input_data(self) -> _SpeciesInput:
        """
        Get input data defining this Species, along with any user-specified data
        provided with its input (YAML) definition.
        """
        phase: cython.pointer(CxxThermoPhase) = self._phase.thermo if self._phase else cython.NULL
        return anymap_to_py(self.species.parameters(phase))

    def update_user_data(self, data: dict[str, _Any]) -> None:
        """
        Add the contents of the provided `dict` as additional fields when generating
        YAML phase definition files with `Solution.write_yaml` or in the data returned
        by `input_data`. Existing keys with matching names are overwritten.
        """
        self.species.input.update(py_to_anymap(data), False)

    def clear_user_data(self) -> None:
        """
        Clear all saved input data, so that the data given by `input_data` or
        `Solution.write_yaml` will only include values generated by Cantera based on
        the current object state.
        """
        self.species.input.clear()

    def __repr__(self):
        return '<Species {}>'.format(self.name)


@cython.cclass
class ThermoPhase(_SolutionBase):
    """
    A phase with an equation of state.

    Class `ThermoPhase` may be used to represent the intensive thermodynamic
    state of a phase of matter, which might be a gas, liquid, or solid.

    Class `ThermoPhase` is not usually instantiated directly. It is used
    as a base class for classes `Solution` and `Interface`.
    """

    def __init__(
        self,
        infile: _Path | str = "",
        name: str = "",
        adjacent: _Sequence[ThermoPhase] = (),
        *,
        origin: _SolutionBase | None = None,
        yaml: str | None = None,
        thermo: str | None = None,
        species: _Sequence[Species] | None = (),
        kinetics: str | None = None,
        reactions: _Sequence[_Reaction] | None = (),
        init: bool = True,
        **kwargs: _Any,
    ) -> None:
        super().__init__(infile, name, adjacent, origin=origin, yaml=yaml,
                         thermo=thermo, species=species, kinetics=kinetics,
                         reactions=reactions, init=init, **kwargs)
        if 'source' not in kwargs:
            self.thermo_basis = mass_basis
        # In composite objects, the ThermoPhase constructor needs to be called first
        # to prevent instantiation of stand-alone 'Kinetics' or 'Transport' objects.
        # The following is used as a sentinel. After initialization, the _references
        # object is used to track whether the ThermoPhase is being used by other
        # objects that require the number of species to remain constant and do not
        # have C++ implementations (e.g. Quantity objects).
        self._references = _weakref.WeakKeyDictionary()
        # validate plasma phase
        self._enable_plasma = False
        if dynamic_cast[CxxPlasmaPhasePtr](self.thermo):
            self._enable_plasma = True
            self.plasma = cython.cast(cython.pointer(CxxPlasmaPhase), self.thermo)

    @property
    def thermo_model(self) -> _ThermoType:
        """
        Return thermodynamic model describing phase.
        """
        return pystr(self.thermo.type())

    @property
    def phase_of_matter(self) -> _PhaseOfMatter:
        """
        Get the thermodynamic phase (gas, liquid, etc.) at the current conditions.
        """
        return pystr(self.thermo.phaseOfMatter())

    def report(self, show_thermo: bool = True,
              threshold: cython.float = 1e-14) -> str:
        """
        Generate a report describing the thermodynamic state of this phase. To
        print the report to the terminal, simply call the phase object. The
        following two statements are equivalent::

        >>> phase()
        >>> print(phase.report())

        :param show_thermo:
            A Boolean argument specifying whether to show phase thermodynamic
            information in the output.
        :param threshold:
            The threshold used to clip data in the output. Values below the threshold
            are not displayed.
        """
        return pystr(self.thermo.report(bool(show_thermo), threshold))

    def __call__(self, *args: _Any, **kwargs: _Any) -> None:
        print(self.report(*args, **kwargs))

    @property
    def is_pure(self) -> bool:
        """
        Returns true if the phase represents a pure (fixed composition) substance
        """
        return self.thermo.isPure()

    @property
    def has_phase_transition(self) -> bool:
        """
        Returns true if the phase represents a substance with phase transitions
        """
        return self.thermo.hasPhaseTransition()

    @property
    def is_compressible(self) -> bool:
        """
        Returns true if the density of the phase is an independent variable defining
        the thermodynamic state of a substance
        """
        return self.thermo.isCompressible()

    @property
    def _native_mode(self) -> _FullState:
        """  Return string acronym representing native state """
        return pystr(self.thermo.nativeMode())

    @property
    def _native_state(
        self,
    ) -> tuple[_StateVariable, _StateVariable, _CompositionVariable]:
        """
        Default properties defining a state
        """
        item: pair[string, cython.size_t]
        native = {pystr(item.first): item.second for item in self.thermo.nativeState()}
        return tuple([i for i, j in sorted(native.items(), key=lambda kv: kv[1])])

    @property
    def _full_states(
        self,
    ) -> dict[frozenset[_StateVariable | _CompositionVariable], _FullState]:
        """
        Sets of parameters which set the full thermodynamic state
        """
        states = self.thermo.fullStates()
        states = [pystr(s) for s in states]
        return {frozenset(k): k for k in states}

    @property
    def _partial_states(
        self,
    ) -> dict[frozenset[_StateVariable], _PropertyPair]:
        """
        Sets of parameters which set a valid partial thermodynamic state
        """
        states = self.thermo.partialStates()
        states = [pystr(s) for s in states]
        return {frozenset(k): k for k in states}

    @property
    def basis(self) -> _Basis:
        """
        Determines whether intensive thermodynamic properties are treated on a
        ``mass`` (per kg) or ``molar`` (per kmol) basis. This affects the values
        returned by the properties `h`, `u`, `s`, `g`, `v`, `density`, `cv`,
        and `cp`, as well as the values used with the state-setting properties
        such as `HPX` and `UV`.
        """
        if self.thermo_basis == mass_basis:
            return 'mass'
        else:
            return 'molar'

    @basis.setter
    def basis(self, value: _Basis) -> None:
        if value == 'mass':
            self.thermo_basis = mass_basis
        elif value == 'molar':
            self.thermo_basis = molar_basis
        else:
            raise ValueError("Valid choices are 'mass' or 'molar'."
                             " Got {!r}.".format(value))

    @cython.cfunc
    def _mass_factor(self) -> cython.double:
        """ Conversion factor from current basis to kg """
        if self.thermo_basis == molar_basis:
            return self.thermo.meanMolecularWeight()
        else:
            return 1.0

    @cython.cfunc
    def _mole_factor(self) -> cython.double:
        """ Conversion factor from current basis to moles """
        if self.thermo_basis == mass_basis:
            return 1.0/self.thermo.meanMolecularWeight()
        else:
            return 1.0

    def equilibrate(self, XY: _PropertyPair, solver: _EquilibriumSolver = 'auto',
                    rtol: cython.double = 1e-9,
                    max_steps: cython.int = 50000, max_iter: cython.int = 100,
                    estimate_equil: cython.int = 0,
                    log_level: _LogLevel = 0) -> None:
        """
        Set to a state of chemical equilibrium holding property pair
        ``XY`` constant.

        :param XY:
            A two-letter string, which must be one of the set::

                ['TP','TV','HP','SP','SV','UV']

        :param solver:
            Specifies the equilibrium solver to use. May be one of the following:

            * ``'element_potential'`` - a fast solver using the element potential
              method
            * ``'gibbs'`` - a slower but more robust Gibbs minimization solver
            * ``'vcs'`` - the VCS non-ideal equilibrium solver
            * ``'auto'`` - The element potential solver will be tried first, then
              if it fails the Gibbs solver will be tried.
        :param rtol:
            The relative error tolerance.
        :param max_steps:
            The maximum number of steps in composition to take to find a converged
            solution.
        :param max_iter:
            For the Gibbs minimization solver, this specifies the number of
            outer iterations on T or P when some property pair other
            than TP is specified.
        :param estimate_equil:
            Integer indicating whether the solver should estimate its own
            initial condition. If 0, the initial mole fraction vector in the
            `ThermoPhase` object is used as the initial condition. If 1, the
            initial mole fraction vector is used if the element abundances are
            satisfied. If -1, the initial mole fraction vector is thrown out,
            and an estimate is formulated.
        :param log_level:
            Set to a value greater than 0 to write diagnostic output.
        """
        self.thermo.equilibrate(stringify(XY.upper()), stringify(solver), rtol,
                                max_steps, max_iter, estimate_equil, log_level)

    ####### Composition, species, and elements ########

    @property
    def n_elements(self) -> int:
        """Number of elements."""
        return self.thermo.nElements()

    @cython.ccall
    def element_index(self, element: str | int) -> cython.int:
        """
        The index of element ``element``, which may be specified as a string or
        an integer. In the latter case, the index is checked for validity and
        returned. If no such element is present, an exception is thrown.
        """
        if isinstance(element, (str, bytes)):
            return self.thermo.elementIndex(stringify(element), True)
        if isinstance(element, (int, float)):
            return self.thermo.checkElementIndex(cython.cast(cython.int, element))

        raise TypeError("'element' must be a string or a number. "
                        f"Got {element!r}.")

    def element_name(self, m: int) -> str:
        """Name of the element with index ``m``."""
        return pystr(self.thermo.elementName(m))

    @property
    def element_names(self) -> list[str]:
        """A list of all the element names."""
        return [self.element_name(m) for m in range(self.n_elements)]

    def atomic_weight(self, m: str | int) -> float:
        """Atomic weight [kg/kmol] of element ``m``"""
        return self.thermo.atomicWeight(self.element_index(m))

    @property
    def atomic_weights(self) -> _Array:
        """Array of atomic weight [kg/kmol] for each element in the mixture."""
        return np.array([self.thermo.atomicWeight(m) for m in range(self.n_elements)])

    @property
    def n_species(self) -> int:
        """Number of species."""
        return self.thermo.nSpecies()

    @property
    def n_selected_species(self) -> int:
        """
        Number of species selected for output (by slicing of Solution object)
        """
        return self._selected_species.size or self.n_species

    def species_name(self, k: cython.int) -> str:
        """Name of the species with index ``k``."""
        return pystr(self.thermo.speciesName(k))

    @property
    def species_names(self) -> list[str]:
        """A list of all the species names."""
        if self._selected_species.size:
            indices = self._selected_species
        else:
            indices = range(self.n_species)
        return [self.species_name(k) for k in indices]

    @cython.ccall
    def species_index(self, species: str | int) -> cython.int:
        """
        The index of species ``species``, which may be specified as a string or
        an integer. In the latter case, the index is checked for validity and
        returned. If no such species is present, an exception is thrown.
        """
        if isinstance(species, (str, bytes)):
            return self.thermo.speciesIndex(stringify(species), True)
        if isinstance(species, (int, float)):
            return self.thermo.checkSpeciesIndex(cython.cast(cython.int, species))
        raise TypeError("'species' must be a string or a number."
                        f" Got {species!r}.")

    @property
    def case_sensitive_species_names(self) -> bool:
        """Enforce case-sensitivity for look up of species names"""
        return self.thermo.caseSensitiveSpecies()

    @case_sensitive_species_names.setter
    def case_sensitive_species_names(self, val: bool) -> None:
        self.thermo.setCaseSensitiveSpecies(bool(val))

    @_overload
    def species(self, k: None = None) -> list[Species]: ...
    @_overload
    def species(self, k: str | int) -> Species: ...
    def species(self, k: str | int | None = None) -> Species | list[Species]:
        """
        Return the `Species` object for species ``k``, where ``k`` is either the
        species index or the species name. If ``k`` is not specified, a list of
        all species objects is returned. Changes to this object do not affect
        the `ThermoPhase` or `Solution` object until the `modify_species`
        function is called.
        """
        if k is None:
            return [self.species(i) for i in range(self.n_species)]

        s = Species(init=False)
        s._phase = self
        if isinstance(k, (str, bytes)):
            s._assign(self.thermo.species(stringify(k)))
        elif isinstance(k, (int, float)):
            s._assign(self.thermo.species(cython.cast(cython.int, k)))
        else:
            raise TypeError("Argument must be a string or a number."
                            " Got {!r}.".format(k))
        return s

    def modify_species(self, k: int, species: Species) -> None:
        """
        Modify the thermodynamic data associated with a species. The species name,
        elemental composition, and type of thermo parameterization must be unchanged.
        """
        self.thermo.modifySpecies(k, species._species)
        if self.kinetics:
            self.kinetics.invalidateCache()

    def add_species(self, species: Species) -> None:
        """
        Add a new species to this phase. Missing elements will be added
        automatically.
        """
        if self._references:
            raise CanteraError('Cannot add species to ThermoPhase object because it'
                ' is being used by a Quantity object.')
        self.thermo.addUndefinedElements()
        self.thermo.addSpecies(species._species)
        species._phase = self
        self.thermo.initThermo()
        if self.kinetics:
            self.kinetics.invalidateCache()

    def add_species_alias(self, name: _Str, alias: _Str) -> None:
        """
        Add the alternate species name ``alias`` for an original species ``name``.
        """
        self.thermo.addSpeciesAlias(stringify(name), stringify(alias))

    def find_isomers(self, comp: _CompositionLike) -> list[str]:
        """
        Find species/isomers matching a composition specified by ``comp``.
        """

        if isinstance(comp, dict):
            iso = self.thermo.findIsomers(comp_map(comp))
        elif isinstance(comp, (str, bytes)):
            iso = self.thermo.findIsomers(stringify(comp))
        else:
            raise CanteraError('Invalid composition')

        return [pystr(b) for b in iso]

    def n_atoms(self, species: str | int, element: str | int) -> float:
        """
        Number of atoms of element ``element`` in species ``species``. The element
        and species may be specified by name or by index.

        >>> phase.n_atoms('CH4','H')
        4.0
        """
        return self.thermo.nAtoms(self.species_index(species),
                                  self.element_index(element))

    @cython.cfunc
    def _getArray1(self, method: thermoMethod1d) -> np.ndarray:
        data = np.empty(self.n_species)
        cdata: cython.double[::1] = data
        method(self.thermo, span[cython.double](
            cython.address(cdata[0]), cython.cast(cython.size_t, data.size)))
        if self._selected_species.size:
            return data[self._selected_species]
        else:
            return data

    @cython.cfunc
    def _setArray1(self, method: thermoMethod1d, values) -> cython.void:
        data: np.ndarray
        view: span[cython.double]

        values = np.squeeze(values)
        if values.ndim == 0:
            values = values[np.newaxis] # corner case for single-species phases

        if len(values) == self.n_species:
            data = np.ascontiguousarray(values, dtype=np.double)
        elif len(values) == len(self._selected_species) != 0:
            data = np.zeros(self.n_species, dtype=np.double)
            for i,k in enumerate(self._selected_species):
                data[k] = values[i]
        else:
            msg = "Got {}. Expected {}".format(len(values), self.n_species)
            if len(self._selected_species):
                msg += ' or {}'.format(len(self._selected_species))
            raise ValueError('Array has incorrect length. ' + msg + '.')
        cdata: cython.double[::1] = data
        method(self.thermo, span[cython.double](
            cython.address(cdata[0]), cython.cast(cython.size_t, data.size)))

    @property
    def molecular_weights(self) -> _Array:
        """Array of species molecular weights (molar masses) [kg/kmol]."""
        return self._getArray1(thermo_getMolecularWeights)

    @property
    def charges(self) -> _Array:
        """Array of species charges [elem. charge]."""
        return self._getArray1(thermo_getCharges)

    @property
    def mean_molecular_weight(self) -> float:
        """The mean molecular weight (molar mass) [kg/kmol]."""
        return self.thermo.meanMolecularWeight()

    @property
    def Y(self) -> _Array:
        """
        Get/Set the species mass fractions. Can be set as an array, as a dictionary,
        or as a string. Always returns an array::

            >>> phase.Y = [0.1, 0, 0, 0.4, 0, 0, 0, 0, 0.5]
            >>> phase.Y = {'H2':0.1, 'O2':0.4, 'AR':0.5}
            >>> phase.Y = 'H2:0.1, O2:0.4, AR:0.5'
            >>> phase.Y
            array([0.1, 0, 0, 0.4, 0, 0, 0, 0, 0.5])
        """
        return self._getArray1(thermo_getMassFractions)

    @Y.setter
    def Y(self, Y: _CompositionLike) -> None:
        if isinstance(Y, (str, bytes)):
            self.thermo.setMassFractionsByName(stringify(Y))
        elif isinstance(Y, dict):
            self.thermo.setMassFractionsByName(comp_map(Y))
        else:
            self._setArray1(thermo_setMassFractions, Y)

    @property
    def X(self) -> _Array:
        """
        Get/Set the species mole fractions. Can be set as an array, as a dictionary,
        or as a string. Always returns an array::

            >>> phase.X = [0.1, 0, 0, 0.4, 0, 0, 0, 0, 0.5]
            >>> phase.X = {'H2':0.1, 'O2':0.4, 'AR':0.5}
            >>> phase.X = 'H2:0.1, O2:0.4, AR:0.5'
            >>> phase.X
            array([0.1, 0, 0, 0.4, 0, 0, 0, 0, 0.5])
        """
        return self._getArray1(thermo_getMoleFractions)

    @X.setter
    def X(self, X: _CompositionLike) -> None:
        if isinstance(X, (str, bytes)):
            self.thermo.setMoleFractionsByName(stringify(X))
        elif isinstance(X, dict):
            self.thermo.setMoleFractionsByName(comp_map(X))
        else:
            self._setArray1(thermo_setMoleFractions, X)

    @property
    def concentrations(self) -> _Array:
        """
        Get/Set the species concentrations. Units are kmol/m³ for bulk phases, kmol/m²
        for surface phases, and kmol/m for edge phases.
        """
        return self._getArray1(thermo_getConcentrations)

    @concentrations.setter
    def concentrations(self, C: _ArrayLike) -> None:
        self._setArray1(thermo_setConcentrations, C)

    def __composition_to_array(self, comp: _CompositionLike, basis: _Basis) -> _Array:
        """take a mixture composition in mole or mass fraction as string,
        dict or array and return array (for internal use)"""
        if (isinstance(comp, str) and ':' not in comp
            and comp in self.species_names):
            comp += ':1.0'

        original_state = self.state

        if basis == 'mole':
            self.TPX = None, None, comp
            arr = np.copy(self.X)
        elif basis == 'mass':
            self.TPY = None, None, comp
            arr = np.copy(self.Y)
        else:
            raise ValueError("basis must either be 'mass' or mole'.")

        self.state = original_state
        return arr

    def set_equivalence_ratio(
        self,
        phi: float,
        fuel: _CompositionLike,
        oxidizer: _CompositionLike,
        basis: _Basis = "mole",
        *,
        diluent: _CompositionLike | None = None,
        fraction: (str
            | dict[_Literal["fuel", "oxidizer", "diluent"], float]
            | None) = None,
    ) -> None:
        """
        Set the composition to a mixture of ``fuel`` and ``oxidizer`` at the
        specified equivalence ratio ``phi``, holding temperature and pressure
        constant. Considers the oxidation of C to CO2, H to H2O and S to SO2.
        Other elements are assumed not to participate in oxidation (that is,
        N ends up as N2). The ``basis`` determines the fuel and oxidizer
        compositions: ``basis='mole'`` means mole fractions (default),
        ``basis='mass'`` means mass fractions. The fuel/oxidizer mixture can be
        be diluted by a ``diluent`` based on a mixing ``fraction``. The amount of
        diluent is quantified as a fraction of fuel, oxidizer or the fuel/oxidizer
        mixture. For more information, see the :doc:`Python example
        </examples/python/thermo/equivalenceRatio>` ::

            >>> gas.set_equivalence_ratio(0.5, 'CH4', 'O2:1.0, N2:3.76', basis='mole')
            >>> gas.mass_fraction_dict()
            {'CH4': 0.02837633052851, 'N2': 0.7452356312613, 'O2': 0.22638803821018}
            >>> gas.set_equivalence_ratio(1.2, 'NH3:0.8,CO:0.2', 'O2:1', basis='mole')
            >>> gas.mass_fraction_dict()
            {'CO': 0.14784006249290, 'NH3': 0.35956645545401, 'O2': 0.49259348205308}

        :param phi:
            Equivalence ratio
        :param fuel:
            Fuel species name or mole/mass fractions as string, array, or dict.
        :param oxidizer:
            Oxidizer species name or mole/mass fractions as a string, array, or dict.
        :param basis:
            Determines if ``fuel`` and ``oxidizer`` are given in mole
            fractions (``basis='mole'``) or mass fractions (``basis='mass'``).
        :param diluent:
            Optional parameter. Required if dilution is used. Specifies the composition
            of the diluent in mole/mass fractions as a string, array or dict.
        :param fraction:
            Optional parameter. Dilutes the fuel/oxidizer mixture with the diluent
            according to ``fraction``. Fraction can refer to the fraction of diluent in
            the  mixture (for example ``fraction="diluent:0.7"`` will create a mixture
            with 30 % fuel/oxidizer and 70 % diluent), the fraction of fuel in the
            mixture (for example ``fraction="fuel:0.1"`` means that the mixture contains
            10 % fuel. The amount of oxidizer is determined from the equivalence ratio
            and the remaining mixture is the diluent) or fraction of oxidizer in the
            mixture (for example ``fraction="oxidizer:0.1"``). The fraction itself is
            interpreted as mole or mass fraction based on ``basis``. The diluent is not
            considered in the computation of the equivalence ratio. Default is no
            dilution or ``fraction=None``. May be given as string or dictionary (for
            example ``fraction={"fuel":0.7}``).
        """
        fuel_comp = np.ascontiguousarray(
                self.__composition_to_array(fuel, basis), dtype=np.double)
        ox_comp = np.ascontiguousarray(
                self.__composition_to_array(oxidizer, basis), dtype=np.double)
        fuel_cdata: cython.double[::1] = fuel_comp
        ox_cdata: cython.double[::1] = ox_comp
        fuel_view: span[cython.double] = span[cython.double](
            cython.address(fuel_cdata[0]), cython.cast(cython.size_t, fuel_comp.size))
        ox_view: span[cython.double] = span[cython.double](
            cython.address(ox_cdata[0]), cython.cast(cython.size_t, ox_comp.size))
        self.thermo.setEquivalenceRatio(phi, fuel_view, ox_view,
                                        ThermoBasis.mass if basis == "mass"
                                                         else ThermoBasis.molar)

        if (fraction is None) != (diluent is None):
            raise ValueError("If dilution is used, both 'fraction' and 'diluent' "
                             "parameters are required.")

        if fraction is None:
            return

        if isinstance(fraction, str):
            fraction_dict = comp_map_to_dict(parseCompString(stringify(fraction)))
        elif isinstance(fraction, dict):
            fraction_dict = fraction
        else:
            raise ValueError("The fraction argument must be given as string or "
                             "dictionary.")

        if len(fraction_dict) != 1:
            raise ValueError("Invalid format for the fraction. Must be provided for "
                             "example as fraction='fuel:0.1'")

        fraction_type  = list(fraction_dict.keys())[0]
        fraction_value = float(list(fraction_dict.values())[0])

        if fraction_value < 0 or fraction_value > 1:
            raise ValueError("The fraction must be between 0 and 1")

        if fraction_type not in ["fuel", "oxidizer", "diluent"]:
            raise ValueError("The fraction must specify 'fuel', 'oxidizer' or "
                             "'diluent'")

        diluent_comp = np.ascontiguousarray(
                self.__composition_to_array(diluent, basis), dtype=np.double)

        # this function changes the composition and fixes temperature and pressure
        T, P = self.T, self.P
        # if 'fraction' is specified for diluent, just scale the mass or mole fractions
        # of the fuel/oxidizer mixture accordingly
        if fraction_type == "diluent":
            if basis == "mole":
                X_fuelox = self.X
                self.X = diluent_comp
                self.X = (1.0 - fraction_value) * X_fuelox + fraction_value * self.X
            else:
                Y_fuelox = self.Y
                self.Y = diluent_comp
                self.Y = (1.0 - fraction_value) * Y_fuelox + fraction_value * self.Y
            self.TP = T, P
            return

        # get the mixture fraction before scaling / diluent addition
        Z_fuel = self.mixture_fraction(fuel, oxidizer, basis)

        if Z_fuel == 0.0 and fraction_type == "fuel":
            raise ValueError("No fuel in the fuel/oxidizer mixture")

        if Z_fuel == 1.0 and fraction_type == "oxidizer":
            raise ValueError("No oxidizer in the fuel/oxidizer mixture")

        if basis == "mass": # for mass basis, it is straight forward
            if fraction_type == "fuel":
                Z = Z_fuel
            else:  # oxidizer
                Z = 1.0 - Z_fuel
            if fraction_value > Z:
                raise ValueError(f"The {fraction_type} fraction after dilution cannot "
                                 "be higher than {fraction_type} fraction in the "
                                 "original mixture.")
            Y_mix = self.Y
            self.Y = diluent_comp
            factor = fraction_value / Z
            self.Y = factor*Y_mix + (1.0 - factor) * self.Y
        else:
            # convert mass based mixture fraction to molar one, Z = kg fuel / kg mixture
            X_mix = self.X
            M_mix = self.mean_molecular_weight
            self.X = fuel_comp
            M_fuel = self.mean_molecular_weight
            Z_fuel_mole = Z_fuel * M_mix / M_fuel # mol fuel / mol mixture
            if fraction_type == "fuel":
                Z = Z_fuel_mole
            else: # oxidizer
                Z = 1.0 - Z_fuel_mole
            if fraction_value > Z:
                raise ValueError(f"The {fraction_type} fuel or oxidizer fraction after "
                                 "dilution cannot be higher than {fraction_type} "
                                 "fraction in the original mixture.")
            self.X = diluent_comp
            factor = fraction_value / Z
            self.X = factor * X_mix + (1.0 - factor) * self.X
        self.TP = T, P

    def set_mixture_fraction(
        self,
        mixture_fraction: float,
        fuel: _CompositionLike,
        oxidizer: _CompositionLike,
        basis: _Basis = 'mole',
    ) -> None:
        """
        Set the composition to a mixture of ``fuel`` and ``oxidizer`` at the
        specified mixture fraction ``mixture_fraction`` (kg fuel / kg mixture), holding
        temperature and pressure constant. Considers the oxidation of C to CO2,
        H to H2O and S to SO2. Other elements are assumed not to participate in
        oxidation (that is, N ends up as N2). The ``basis`` determines the composition
        of fuel and oxidizer: ``basis='mole'`` (default) means mole fractions,
        ``basis='mass'`` means mass fractions. For more information, see the
        :doc:`Python example </examples/python/thermo/equivalenceRatio>` ::

            >>> gas.set_mixture_fraction(0.5, 'CH4', 'O2:1.0, N2:3.76')
            >>> gas.mass_fraction_dict()
            {'CH4': 0.5, 'N2': 0.38350014242997776, 'O2': 0.11649985757002226}
            >>> gas.set_mixture_fraction(0.5, {'NH3':0.8, 'CO':0.2}, 'O2:1.0')
            >>> gas.mass_fraction_dict()
            {'CO': 0.145682068778996, 'NH3': 0.354317931221004, 'O2': 0.5}

        :param mixture_fraction:
            Mixture fraction (kg fuel / kg mixture)
        :param fuel:
            Fuel species name or mole/mass fractions as string, array, or dict.
        :param oxidizer:
            Oxidizer species name or mole/mass fractions as a string, array, or
            dict.
        :param basis: determines if ``fuel`` and ``oxidizer`` are given in mole
            fractions (``basis='mole'``) or mass fractions (``basis='mass'``)
        """
        f = np.ascontiguousarray(self.__composition_to_array(fuel, basis), dtype=np.double)
        o = np.ascontiguousarray(self.__composition_to_array(oxidizer, basis), dtype=np.double)
        fcdata: cython.double[::1] = f
        ocdata: cython.double[::1] = o
        fuel_view: span[cython.double] = span[cython.double](
            cython.address(fcdata[0]), cython.cast(cython.size_t, f.size))
        ox_view: span[cython.double] = span[cython.double](
            cython.address(ocdata[0]), cython.cast(cython.size_t, o.size))
        self.thermo.setMixtureFraction(mixture_fraction, fuel_view, ox_view,
            ThermoBasis.mass if basis == 'mass' else ThermoBasis.molar)

    def equivalence_ratio(
        self,
        fuel: _CompositionLike | None = None,
        oxidizer: _CompositionLike | None = None,
        basis: _Basis = "mole",
        include_species: list[str | int] | None = None,
    ) -> float:
        r"""
        Get the equivalence ratio :math:`\phi` of the current mixture, which is a
        conserved quantity. Considers the oxidation of C to CO2, H to H2O
        and S to SO2. Other elements are assumed not to participate in oxidation
        (that is, N ends up as N2). If fuel and oxidizer are not specified, the
        equivalence ratio is computed from the available oxygen and the
        required oxygen for complete oxidation:

        .. math:: \phi = \frac{Z_{\mathrm{mole},C} + Z_{\mathrm{mole},S}
                  + \frac{1}{4}Z_{\mathrm{mole},H}} {\frac{1}{2}Z_{\mathrm{mole},O}}

        where :math:`Z_{\mathrm{mole},e}` is the elemental mole fraction of element
        :math:`e`. If the fuel and oxidizer compositions are specified, :math:`\phi` is
        computed from:

        .. math:: \phi = \frac{Z}{1-Z}\frac{1-Z_{\mathrm{st}}}{Z_{\mathrm{st}}}

        where :math:`Z` is the Bilger mixture fraction and :math:`Z_{\mathrm{st}}`
        the Bilger mixture fraction at stoichiometric conditions.
        The ``basis`` determines the composition of fuel and oxidizer:
        ``basis='mole'`` (default) means mole fractions, ``basis='mass'`` means
        mass fractions. Note that this definition takes all species into account.
        In case certain species like inert diluents should be ignored, a
        list of species can be provided with ``include_species``. This means that
        only these species are considered for the computation of the equivalence
        ratio. For more information, see the
        :doc:`Python example </examples/python/thermo/equivalenceRatio>` ::

            >>> gas.set_equivalence_ratio(0.5, fuel='CH3:0.5, CH3OH:.5, N2:0.125', oxidizer='O2:0.21, N2:0.79, NO:0.01')
            >>> gas.equivalence_ratio(fuel='CH3:0.5, CH3OH:.5, N2:0.125', oxidizer='O2:0.21, N2:0.79, NO:0.01')
            0.5

        :param fuel:
            Fuel species name or mole/mass fractions as string, array, or dict.
        :param oxidizer:
            Oxidizer species name or mole/mass fractions as a string, array, or dict.
        :param basis:
            Determines if ``fuel`` and ``oxidizer`` are given in mole fractions
            (``basis="mole"``) or mass fractions (``basis="mass"``)
        :param include_species:
            List of species names (optional). Only these species are considered for the
            computation of the equivalence ratio. By default, all species are considered
        """
        if include_species is not None:
            # remove unwanted species temporarily
            Y = np.zeros(self.n_species)
            indices = [self.species_index(s) for s in include_species]
            for k in indices:
                Y[k] = self.Y[k]
            T_orig, P_orig, Y_orig = self.T, self.P, self.Y
            self.Y = Y

        if fuel is None and oxidizer is None:
            phi = self.thermo.equivalenceRatio()
            if include_species is not None:
                self.TPY = T_orig, P_orig, Y_orig
            return phi

        f = np.ascontiguousarray(
                self.__composition_to_array(fuel, basis), dtype=np.double)
        o = np.ascontiguousarray(
                self.__composition_to_array(oxidizer, basis), dtype=np.double)
        fcdata: cython.double[::1] = f
        ocdata: cython.double[::1] = o
        fuel_view: span[cython.double] = span[cython.double](
            cython.address(fcdata[0]), cython.cast(cython.size_t, f.size))
        ox_view: span[cython.double] = span[cython.double](
            cython.address(ocdata[0]), cython.cast(cython.size_t, o.size))
        phi = self.thermo.equivalenceRatio(fuel_view, ox_view,
            ThermoBasis.mass if basis == "mass" else ThermoBasis.molar)
        if include_species is not None:
            self.TPY = T_orig, P_orig, Y_orig
        return phi

    def mixture_fraction(
        self,
        fuel: _CompositionLike,
        oxidizer: _CompositionLike,
        basis: _Basis = 'mole',
        element: str | int = "Bilger",
    ) -> float:
        r"""
        Get the mixture fraction of the current mixture in
        (kg fuel / (kg oxidizer + kg fuel)). This is a quantity that is conserved after
        oxidation. Considers the oxidation of C to CO2, H to H2O and S to SO2. Other
        elements are assumed not to participate in oxidation (that is, N ends up as N2).
        The ``basis`` determines the composition of fuel and oxidizer:
        ``basis="mole"`` (default) means mole fractions, ``basis="mass"`` means mass
        fractions. The mixture fraction can be computed from a single element (for
        example, carbon with ``element="C"``)

        .. math:: Z_m = \frac{Z_{\mathrm{mass},m}-Z_{\mathrm{mass},m,\mathrm{ox}}}
            {Z_{\mathrm{mass},\mathrm{fuel}}-Z_{\mathrm{mass},m,\mathrm{ox}}}

        where :math:`Z_{\mathrm{mass},m}` is the elemental mass fraction of
        element :math:`m` in the mixture, and :math:`Z_{\mathrm{mass},m,\mathrm{ox}}`
        and :math:`Z_{\mathrm{mass},\mathrm{fuel}}` are the elemental mass fractions of
        the oxidizer and fuel, or from the Bilger mixture fraction
        (``element="Bilger"``), which considers the elements C, S, H and O
        :cite:p:`bilger1979`. The Bilger mixture fraction is computed by default:

        .. math:: Z_m = Z_{\mathrm{Bilger}} = \frac{\beta-\beta_{\mathrm{ox}}}
            {\beta_{\mathrm{fuel}}-\beta_{\mathrm{ox}}}

        with

        .. math:: \beta = 2\frac{Z_C}{M_C}+2\frac{Z_S}{M_S}+\frac{1}{2}\frac{Z_H}{M_H}
            - \frac{Z_O}{M_O}

        and :math:`M_m` the atomic weight of element :math:`m`.
        For more information, see the
        :doc:`Python example </examples/python/thermo/equivalenceRatio>` ::

            >>> gas.set_mixture_fraction(0.5, 'CH3:0.5, CH3OH:0.5, N2:0.125', 'O2:0.21, N2:0.79, NO:0.01')
            >>> gas.mixture_fraction('CH3:0.5, CH3OH:0.5, N2:0.125', 'O2:0.21, N2:0.79, NO:.01')
            0.5

        :param fuel:
            Fuel species name or mole/mass fractions as string, array, or dict.
        :param oxidizer:
            Oxidizer species name or mole/mass fractions as a string, array, or
            dict.
        :param basis:
            Determines if ``fuel`` and ``oxidizer`` are given in mole
            fractions (``basis='mole'``) or mass fractions (``basis='mass'``)
        :param element:
            Computes the mixture fraction from the specified elemental
            mass fraction (given by element name or element index) or as
            the Bilger mixture fraction (default)
        """
        f = np.ascontiguousarray(self.__composition_to_array(fuel, basis), dtype=np.double)
        o = np.ascontiguousarray(self.__composition_to_array(oxidizer, basis), dtype=np.double)

        if isinstance(element, (str, bytes)):
            e_name = element
        else:
            e_name = self.element_name(self.element_index(element))

        fcdata: cython.double[::1] = f
        ocdata: cython.double[::1] = o
        fuel_view: span[cython.double] = span[cython.double](
            cython.address(fcdata[0]), cython.cast(cython.size_t, f.size))
        ox_view: span[cython.double] = span[cython.double](
            cython.address(ocdata[0]), cython.cast(cython.size_t, o.size))
        return self.thermo.mixtureFraction(
            fuel_view, ox_view,
            ThermoBasis.mass if basis=='mass' else ThermoBasis.molar,
            stringify(e_name))

    def stoich_air_fuel_ratio(
        self,
        fuel: _CompositionLike,
        oxidizer: _CompositionLike,
        basis: _Basis = 'mole',
    ) -> float:
        """
        Get the stoichiometric air to fuel ratio (kg oxidizer / kg fuel). Considers the
        oxidation of C to CO2, H to H2O and S to SO2. Other elements are assumed
        not to participate in oxidation (that is, N ends up as N2).
        The ``basis`` determines the composition of fuel and oxidizer: ``basis='mole'`` (default)
        means mole fractions, ``basis='mass'`` means mass fractions::

            >>> gas.set_mixture_fraction(0.5, 'CH3:0.5, CH3OH:.5, N2:0.125', 'O2:0.21, N2:0.79, NO:0.01')
            >>> gas.stoich_air_fuel_ratio('CH3:0.5, CH3OH:.5, N2:0.125', 'O2:0.21, N2:0.79, NO:0.01')
            8.148040722239438

        :param fuel:
            Fuel species name or mole/mass fractions as string, array, or dict.
        :param oxidizer:
            Oxidizer species name or mole/mass fractions as a string, array, or
            dict.
        :param basis:
            Determines if ``fuel`` and ``oxidizer`` are given in mole
            fractions (``basis='mole'``) or mass fractions (``basis='mass'``)

        """
        f = np.ascontiguousarray(self.__composition_to_array(fuel, basis), dtype=np.double)
        o = np.ascontiguousarray(self.__composition_to_array(oxidizer, basis), dtype=np.double)
        fcdata: cython.double[::1] = f
        ocdata: cython.double[::1] = o
        fuel_view: span[cython.double] = span[cython.double](
            cython.address(fcdata[0]), cython.cast(cython.size_t, f.size))
        ox_view: span[cython.double] = span[cython.double](
            cython.address(ocdata[0]), cython.cast(cython.size_t, o.size))
        return self.thermo.stoichAirFuelRatio(fuel_view, ox_view,
            ThermoBasis.mass if basis=='mass' else ThermoBasis.molar)

    def elemental_mass_fraction(self, m: str | int) -> float:
        r"""
        Get the elemental mass fraction :math:`Z_{\mathrm{mass},m}` of element
        :math:`m` as defined by:

        .. math:: Z_{\mathrm{mass},m} = \sum_k \frac{a_{m,k} M_m}{M_k} Y_k

        with :math:`a_{m,k}` being the number of atoms of element :math:`m` in
        species :math:`k`, :math:`M_m` the atomic weight of element :math:`m`,
        :math:`M_k` the molecular weight of species :math:`k`, and :math:`Y_k`
        the mass fraction of species :math:`k`::

            >>> phase.elemental_mass_fraction('H')
            1.0

        :param m:
            Base element, may be specified by name or by index.
        """
        return self.thermo.elementalMassFraction(self.element_index(m))

    def elemental_mole_fraction(self, m: str | int) -> float:
        r"""
        Get the elemental mole fraction :math:`Z_{\mathrm{mole},m}` of element
        :math:`m` (the number of atoms of element m divided by the total number
        of atoms) as defined by:

        .. math:: Z_{\mathrm{mole},m} = \frac{\sum_k a_{m,k} X_k}
                                             {\sum_k \sum_j a_{j,k} X_k}

        with :math:`a_{m,k}` being the number of atoms of element :math:`m` in
        species :math:`k`, :math:`\sum_j` being a sum over all elements, and
        :math:`X_k` being the mole fraction of species :math:`k`::

            >>> phase.elemental_mole_fraction('H')
            1.0

        :param m:
            Base element, may be specified by name or by index.
        """
        return self.thermo.elementalMoleFraction(self.element_index(m))

    def set_unnormalized_mass_fractions(self, Y: _ArrayLike) -> None:
        """
        Set the mass fractions without normalizing to force ``sum(Y) == 1.0``.
        Useful primarily when calculating derivatives with respect to ``Y[k]`` by
        finite difference.
        """
        if len(Y) == self.n_species:
            data = np.ascontiguousarray(Y, dtype=np.double)
        else:
            raise ValueError("Array has incorrect length."
                 " Got {}, expected {}.".format(len(Y), self.n_species))
        cdata: cython.double[::1] = data
        self.thermo.setMassFractions_NoNorm(span[cython.double](
            cython.address(cdata[0]), cython.cast(cython.size_t, data.size)))

    def set_unnormalized_mole_fractions(self, X: _ArrayLike) -> None:
        """
        Set the mole fractions without normalizing to force ``sum(X) == 1.0``.
        Useful primarily when calculating derivatives with respect to ``X[k]``
        by finite difference.
        """
        if len(X) == self.n_species:
            data = np.ascontiguousarray(X, dtype=np.double)
        else:
            raise ValueError("Array has incorrect length."
                " Got {}, expected {}.".format(len(X), self.n_species))
        cdata: cython.double[::1] = data
        self.thermo.setMoleFractions_NoNorm(span[cython.double](
            cython.address(cdata[0]), cython.cast(cython.size_t, data.size)))

    def mass_fraction_dict(self, threshold: cython.double = 0.0) -> dict[str, float]:
        """
        Return a dictionary giving the mass fraction for each species by name where the
        mass fraction is greater than ``threshold``.
        """
        item: pair[string, cython.double]
        Y = self.thermo.getMassFractionsByName(threshold)
        return {pystr(item.first):item.second for item in Y}

    def mole_fraction_dict(self, threshold: cython.double = 0.0) -> dict[str, float]:
        """
        Return a dictionary giving the mole fraction for each species by name where the
        mole fraction is greater than ``threshold``.
        """
        item: pair[string, cython.double]
        X = self.thermo.getMoleFractionsByName(threshold)
        return {pystr(item.first):item.second for item in X}


    ######## Read-only thermodynamic properties ########

    @property
    def P(self) -> float:
        """Pressure [Pa]."""
        return self.thermo.pressure()

    @property
    def T(self) -> float:
        """Temperature [K]."""
        return self.thermo.temperature()

    @property
    def density(self) -> float:
        """Density [kg/m³ or kmol/m³] depending on `basis`."""
        return self.thermo.density() / self._mass_factor()

    @property
    def density_mass(self) -> float:
        """(Mass) density [kg/m³]."""
        return self.thermo.density()

    @property
    def density_mole(self) -> float:
        """Molar density [kmol/m³]."""
        return self.thermo.molarDensity()

    @property
    def v(self) -> float:
        """Specific volume [m³/kg or m³/kmol] depending on `basis`."""
        return self._mass_factor() / self.thermo.density()

    @property
    def volume_mass(self) -> float:
        """Specific volume [m³/kg]."""
        return 1.0 / self.thermo.density()

    @property
    def volume_mole(self) -> float:
        """Molar volume [m³/kmol]."""
        return self.thermo.molarVolume()

    @property
    def u(self) -> float:
        """Internal energy in [J/kg or J/kmol]."""
        return self.thermo.intEnergy_mole() * self._mole_factor()

    @property
    def int_energy_mole(self) -> float:
        """Molar internal energy [J/kmol]."""
        return self.thermo.intEnergy_mole()

    @property
    def int_energy_mass(self) -> float:
        """Specific internal energy [J/kg]."""
        return self.thermo.intEnergy_mass()

    @property
    def h(self) -> float:
        """Enthalpy [J/kg or J/kmol] depending on `basis`."""
        return self.thermo.enthalpy_mole() * self._mole_factor()

    @property
    def enthalpy_mole(self) -> float:
        """Molar enthalpy [J/kmol]."""
        return self.thermo.enthalpy_mole()

    @property
    def enthalpy_mass(self) -> float:
        """Specific enthalpy [J/kg]."""
        enter_operation(PythonOperationKind.Read)
        try:
            return self.thermo.enthalpy_mass()
        finally:
            leave_operation()

    @property
    def s(self) -> float:
        """Entropy [J/kg/K or J/kmol/K] depending on `basis`."""
        return self.thermo.entropy_mole() * self._mole_factor()

    @property
    def entropy_mole(self) -> float:
        """Molar entropy [J/kmol/K]."""
        return self.thermo.entropy_mole()

    @property
    def entropy_mass(self) -> float:
        """Specific entropy [J/kg/K]."""
        return self.thermo.entropy_mass()

    @property
    def g(self) -> float:
        """Gibbs free energy [J/kg or J/kmol] depending on `basis`."""
        return self.thermo.gibbs_mole() * self._mole_factor()

    @property
    def gibbs_mole(self) -> float:
        """Molar Gibbs free energy [J/kmol]."""
        return self.thermo.gibbs_mole()

    @property
    def gibbs_mass(self) -> float:
        """Specific Gibbs free energy [J/kg]."""
        return self.thermo.gibbs_mass()

    @property
    def cv(self) -> float:
        """
        Heat capacity at constant volume and composition
        [J/kg/K or J/kmol/K depending on `basis`].
        """
        return self.thermo.cv_mole() * self._mole_factor()

    @property
    def cv_mole(self) -> float:
        """Molar heat capacity at constant volume and composition [J/kmol/K]."""
        return self.thermo.cv_mole()

    @property
    def cv_mass(self) -> float:
        """Specific heat capacity at constant volume and composition [J/kg/K]."""
        return self.thermo.cv_mass()

    @property
    def cp(self) -> float:
        """
        Heat capacity at constant pressure and composition.
        [J/kg/K or J/kmol/K depending on `basis`]
        """
        return self.thermo.cp_mole() * self._mole_factor()

    @property
    def cp_mole(self) -> float:
        """Molar heat capacity at constant pressure and composition [J/kmol/K]."""
        return self.thermo.cp_mole()

    @property
    def cp_mass(self) -> float:
        """Specific heat capacity at constant pressure and composition [J/kg/K]."""
        return self.thermo.cp_mass()

    @property
    def critical_temperature(self) -> float:
        """Critical temperature [K]."""
        return self.thermo.critTemperature()

    @property
    def critical_pressure(self) -> float:
        """Critical pressure [Pa]."""
        return self.thermo.critPressure()

    @property
    def critical_density(self) -> float:
        """Critical density [kg/m³ or kmol/m³] depending on `basis`."""
        return self.thermo.critDensity() / self._mass_factor()

    @property
    def P_sat(self) -> float:
        """Saturation pressure [Pa] at the current temperature."""
        return self.thermo.satPressure(self.T)

    @property
    def T_sat(self) -> float:
        """Saturation temperature [K] at the current pressure."""
        return self.thermo.satTemperature(self.P)

    @property
    def auxiliary_data(self) -> dict[str, _Any]:
        """
        Intermediate or model-specific parameters used by particular
        derived classes.
        """
        values: CxxAnyMap = self.thermo.getAuxiliaryData()
        return anymap_to_py(values)

    ######## Methods to get/set the complete thermodynamic state ########

    @property
    def state_size(self) -> int:
        """
        Return size of vector defining internal state of the phase.
        """
        return self.thermo.stateSize()

    @property
    def state(self) -> _Array:
        """
        Get/Set the full thermodynamic state as a single array, arranged as
        [temperature, density, mass fractions] for most phases. Useful mainly
        in cases where it is desired to store many states in a multidimensional
        array.
        """
        state = np.empty(self.state_size)
        cstate: cython.double[::1] = state
        self.thermo.saveState(span[cython.double](
            cython.address(cstate[0]), cython.cast(cython.size_t, len(state))))
        return state

    @state.setter
    def state(self, state: _ArrayLike) -> None:
        cstate_arr = np.asarray(state)
        cstate: cython.double[::1] = cstate_arr
        self.thermo.restoreState(span[cython.double](
            cython.address(cstate[0]), cython.cast(cython.size_t, len(cstate_arr))))

    @property
    def TD(self) -> tuple[float, float]:
        """Get/Set temperature [K] and density [kg/m³ or kmol/m³]."""
        return self.T, self.density

    @TD.setter
    def TD(self, values: _State2Setter) -> None:
        assert len(values) == 2, 'incorrect number of values'
        T = values[0] if values[0] is not None else self.T
        D = values[1] if values[1] is not None else self.density
        self.thermo.setState_TD(T, D * self._mass_factor())

    @property
    def TDX(self) -> tuple[float, float, _Array]:
        """
        Get/Set temperature [K], density [kg/m³ or kmol/m³], and mole fractions.
        """
        return self.T, self.density, self.X

    @TDX.setter
    def TDX(self, values: _StateSetter) -> None:
        assert len(values) == 3, 'incorrect number of values'
        T = values[0] if values[0] is not None else self.T
        D = values[1] if values[1] is not None else self.density
        self.X = values[2]
        self.thermo.setState_TD(T, D * self._mass_factor())

    @property
    def TDY(self) -> tuple[float, float, _Array]:
        """
        Get/Set temperature [K] and density [kg/m³ or kmol/m³], and mass fractions.
        """
        return self.T, self.density, self.Y

    @TDY.setter
    def TDY(self, values: _StateSetter) -> None:
        assert len(values) == 3, 'incorrect number of values'
        T = values[0] if values[0] is not None else self.T
        D = values[1] if values[1] is not None else self.density
        self.Y = values[2]
        self.thermo.setState_TD(T, D * self._mass_factor())

    @property
    def TP(self) -> tuple[float, float]:
        """Get/Set temperature [K] and pressure [Pa]."""
        enter_operation(PythonOperationKind.Read)
        try:
            return self.T, self.P
        finally:
            leave_operation()

    @TP.setter
    def TP(self, values: _State2Setter) -> None:
        # Indexing and numeric conversion can execute arbitrary Python code.
        assert len(values) == 2, 'incorrect number of values'
        temperature = values[0]
        pressure = values[1]
        T: cython.double = 0.0 if temperature is None else temperature
        P: cython.double = 0.0 if pressure is None else pressure
        enter_operation(PythonOperationKind.Write)
        try:
            if temperature is None:
                T = self.thermo.temperature()
            if pressure is None:
                P = self.thermo.pressure()
            self.thermo.setState_TP(T, P)
        finally:
            leave_operation()

    @property
    def TPX(self) -> tuple[float, float, _Array]:
        """Get/Set temperature [K], pressure [Pa], and mole fractions."""
        enter_operation(PythonOperationKind.Read)
        try:
            return self.T, self.P, self.X
        finally:
            leave_operation()

    @TPX.setter
    def TPX(self, values: _StateSetter) -> None:
        enter_operation(PythonOperationKind.Write)
        try:
            assert len(values) == 3, 'incorrect number of values'
            T = values[0] if values[0] is not None else self.T
            P = values[1] if values[1] is not None else self.P
            self.X = values[2]
            self.thermo.setState_TP(T, P)
        finally:
            leave_operation()

    @property
    def TPY(self) -> tuple[float, float, _Array]:
        """Get/Set temperature [K], pressure [Pa], and mass fractions."""
        return self.T, self.P, self.Y

    @TPY.setter
    def TPY(self, values: _StateSetter) -> None:
        assert len(values) == 3, 'incorrect number of values'
        T = values[0] if values[0] is not None else self.T
        P = values[1] if values[1] is not None else self.P
        self.Y = values[2]
        self.thermo.setState_TP(T, P)

    @property
    def UV(self) -> tuple[float, float]:
        """
        Get/Set internal energy [J/kg or J/kmol] and specific volume [m³/kg or m³/kmol].
        """
        return self.u, self.v

    @UV.setter
    def UV(self, values: _State2Setter) -> None:
        assert len(values) == 2, 'incorrect number of values'
        U = values[0] if values[0] is not None else self.u
        V = values[1] if values[1] is not None else self.v
        self.thermo.setState_UV(U / self._mass_factor(),
                                V / self._mass_factor())

    @property
    def UVX(self) -> tuple[float, float, _Array]:
        """
        Get/Set internal energy [J/kg or J/kmol], specific volume [m³/kg or m³/kmol],
        and mole fractions.
        """
        return self.u, self.v, self.X

    @UVX.setter
    def UVX(self, values: _StateSetter) -> None:
        assert len(values) == 3, 'incorrect number of values'
        U = values[0] if values[0] is not None else self.u
        V = values[1] if values[1] is not None else self.v
        self.X = values[2]
        self.thermo.setState_UV(U / self._mass_factor(),
                                V / self._mass_factor())

    @property
    def UVY(self) -> tuple[float, float, _Array]:
        """
        Get/Set internal energy [J/kg or J/kmol], specific volume [m³/kg or m³/kmol],
        and mass fractions.
        """
        return self.u, self.v, self.Y

    @UVY.setter
    def UVY(self, values: _StateSetter) -> None:
        assert len(values) == 3, 'incorrect number of values'
        U = values[0] if values[0] is not None else self.u
        V = values[1] if values[1] is not None else self.v
        self.Y = values[2]
        self.thermo.setState_UV(U / self._mass_factor(),
                                V / self._mass_factor())

    @property
    def DP(self) -> tuple[float, float]:
        """Get/Set density [kg/m³] and pressure [Pa]."""
        return self.density, self.P

    @DP.setter
    def DP(self, values: _State2Setter) -> None:
        assert len(values) == 2, 'incorrect number of values'
        D = values[0] if values[0] is not None else self.density
        P = values[1] if values[1] is not None else self.P
        self.thermo.setState_DP(D*self._mass_factor(), P)

    @property
    def DPX(self) -> tuple[float, float, _Array]:
        """Get/Set density [kg/m³], pressure [Pa], and mole fractions."""
        return self.density, self.P, self.X

    @DPX.setter
    def DPX(self, values: _StateSetter) -> None:
        assert len(values) == 3, 'incorrect number of values'
        D = values[0] if values[0] is not None else self.density
        P = values[1] if values[1] is not None else self.P
        self.X = values[2]
        self.thermo.setState_DP(D*self._mass_factor(), P)

    @property
    def DPY(self) -> tuple[float, float, _Array]:
        """Get/Set density [kg/m³], pressure [Pa], and mass fractions."""
        return self.density, self.P, self.Y

    @DPY.setter
    def DPY(self, values: _StateSetter) -> None:
        assert len(values) == 3, 'incorrect number of values'
        D = values[0] if values[0] is not None else self.density
        P = values[1] if values[1] is not None else self.P
        self.Y = values[2]
        self.thermo.setState_DP(D*self._mass_factor(), P)

    @property
    def HP(self) -> tuple[float, float]:
        """Get/Set enthalpy [J/kg or J/kmol] and pressure [Pa]."""
        return self.h, self.P

    @HP.setter
    def HP(self, values: _State2Setter) -> None:
        assert len(values) == 2, 'incorrect number of values'
        H = values[0] if values[0] is not None else self.h
        P = values[1] if values[1] is not None else self.P
        self.thermo.setState_HP(H / self._mass_factor(), P)

    @property
    def HPX(self) -> tuple[float, float, _Array]:
        """Get/Set enthalpy [J/kg or J/kmol], pressure [Pa] and mole fractions."""
        return self.h, self.P, self.X

    @HPX.setter
    def HPX(self, values: _StateSetter) -> None:
        assert len(values) == 3, 'incorrect number of values'
        H = values[0] if values[0] is not None else self.h
        P = values[1] if values[1] is not None else self.P
        self.X = values[2]
        self.thermo.setState_HP(H / self._mass_factor(), P)

    @property
    def HPY(self) -> tuple[float, float, _Array]:
        """Get/Set enthalpy [J/kg or J/kmol], pressure [Pa] and mass fractions."""
        return self.h, self.P, self.Y

    @HPY.setter
    def HPY(self, values: _StateSetter) -> None:
        assert len(values) == 3, 'incorrect number of values'
        H = values[0] if values[0] is not None else self.h
        P = values[1] if values[1] is not None else self.P
        self.Y = values[2]
        self.thermo.setState_HP(H / self._mass_factor(), P)

    @property
    def SP(self) -> tuple[float, float]:
        """Get/Set entropy [J/kg/K or J/kmol/K] and pressure [Pa]."""
        return self.s, self.P

    @SP.setter
    def SP(self, values: _State2Setter) -> None:
        assert len(values) == 2, 'incorrect number of values'
        S = values[0] if values[0] is not None else self.s
        P = values[1] if values[1] is not None else self.P
        self.thermo.setState_SP(S / self._mass_factor(), P)

    @property
    def SPX(self) -> tuple[float, float, _Array]:
        """Get/Set entropy [J/kg/K or J/kmol/K], pressure [Pa], and mole fractions."""
        return self.s, self.P, self.X

    @SPX.setter
    def SPX(self, values: _StateSetter) -> None:
        assert len(values) == 3, 'incorrect number of values'
        S = values[0] if values[0] is not None else self.s
        P = values[1] if values[1] is not None else self.P
        self.X = values[2]
        self.thermo.setState_SP(S / self._mass_factor(), P)

    @property
    def SPY(self) -> tuple[float, float, _Array]:
        """Get/Set entropy [J/kg/K or J/kmol/K], pressure [Pa], and mass fractions."""
        return self.s, self.P, self.Y

    @SPY.setter
    def SPY(self, values: _StateSetter) -> None:
        assert len(values) == 3, 'incorrect number of values'
        S = values[0] if values[0] is not None else self.s
        P = values[1] if values[1] is not None else self.P
        self.Y = values[2]
        self.thermo.setState_SP(S / self._mass_factor(), P)

    @property
    def SV(self) -> tuple[float, float]:
        """
        Get/Set entropy [J/kg/K or J/kmol/K] and specific volume [m³/kg or m³/kmol].
        """
        return self.s, self.v

    @SV.setter
    def SV(self, values: _State2Setter) -> None:
        assert len(values) == 2, 'incorrect number of values'
        S = values[0] if values[0] is not None else self.s
        V = values[1] if values[1] is not None else self.v
        self.thermo.setState_SV(S / self._mass_factor(),
                                V / self._mass_factor())

    @property
    def SVX(self) -> tuple[float, float, _Array]:
        """
        Get/Set entropy [J/kg/K or J/kmol/K], specific volume [m³/kg or m³/kmol], and
        mole fractions.
        """
        return self.s, self.v, self.X

    @SVX.setter
    def SVX(self, values: _StateSetter) -> None:
        assert len(values) == 3, 'incorrect number of values'
        S = values[0] if values[0] is not None else self.s
        V = values[1] if values[1] is not None else self.v
        self.X = values[2]
        self.thermo.setState_SV(S / self._mass_factor(),
                                V / self._mass_factor())

    @property
    def SVY(self) -> tuple[float, float, _Array]:
        """
        Get/Set entropy [J/kg/K or J/kmol/K], specific volume [m³/kg or m³/kmol], and
        mass fractions.
        """
        return self.s, self.v, self.Y

    @SVY.setter
    def SVY(self, values: _StateSetter) -> None:
        assert len(values) == 3, 'incorrect number of values'
        S = values[0] if values[0] is not None else self.s
        V = values[1] if values[1] is not None else self.v
        self.Y = values[2]
        self.thermo.setState_SV(S / self._mass_factor(),
                                V / self._mass_factor())

    # partial molar / non-dimensional properties
    @property
    def partial_molar_enthalpies(self) -> _Array:
        """Array of species partial molar enthalpies [J/kmol]."""
        return self._getArray1(thermo_getPartialMolarEnthalpies)

    @property
    def partial_molar_entropies(self) -> _Array:
        """Array of species partial molar entropies [J/kmol/K]."""
        return self._getArray1(thermo_getPartialMolarEntropies)

    @property
    def partial_molar_int_energies(self) -> _Array:
        """Array of species partial molar internal energies [J/kmol]."""
        return self._getArray1(thermo_getPartialMolarIntEnergies)

    @property
    def partial_molar_int_energies_TV(self) -> _Array:
        r"""
        Array of species `\tilde{u}_k = (\partial U/\partial n_k)_{T,V,n_{j\ne k}}`
        values [J/kmol].

        .. versionadded:: 4.0
        """
        return self._getArray1(thermo_getPartialMolarIntEnergies_TV)

    @property
    def chemical_potentials(self) -> _Array:
        """Array of species chemical potentials [J/kmol]."""
        return self._getArray1(thermo_getChemPotentials)

    @property
    def electrochemical_potentials(self) -> _Array:
        """Array of species electrochemical potentials [J/kmol]."""
        return self._getArray1(thermo_getElectrochemPotentials)

    @property
    def partial_molar_cp(self) -> _Array:
        """
        Array of species partial molar specific heat capacities at constant
        pressure [J/kmol/K].
        """
        return self._getArray1(thermo_getPartialMolarCp)

    @property
    def partial_molar_cv_TV(self) -> _Array:
        r"""
        Array of species `\tilde{c}_{v,k} = (\partial \tilde{u}_k/\partial T)_{V,n}`
        values [J/kmol/K].

        .. versionadded:: 4.0
        """
        return self._getArray1(thermo_getPartialMolarCv_TV)

    @property
    def partial_molar_volumes(self) -> _Array:
        """Array of species partial molar volumes [m³/kmol]."""
        return self._getArray1(thermo_getPartialMolarVolumes)

    @property
    def standard_enthalpies_RT(self) -> _Array:
        """
        Array of nondimensional species standard-state enthalpies at the
        current temperature and pressure.
        """
        return self._getArray1(thermo_getEnthalpy_RT)

    @property
    def standard_entropies_R(self) -> _Array:
        """
        Array of nondimensional species standard-state entropies at the
        current temperature and pressure.
        """
        return self._getArray1(thermo_getEntropy_R)

    @property
    def standard_int_energies_RT(self) -> _Array:
        """
        Array of nondimensional species standard-state internal energies at the
        current temperature and pressure.
        """
        return self._getArray1(thermo_getIntEnergy_RT)

    @property
    def standard_gibbs_RT(self) -> _Array:
        """
        Array of nondimensional species standard-state Gibbs free energies at
        the current temperature and pressure.
        """
        return self._getArray1(thermo_getGibbs_RT)

    @property
    def standard_cp_R(self) -> _Array:
        """
        Array of nondimensional species standard-state specific heat capacities
        at constant pressure at the current temperature and pressure.
        """
        return self._getArray1(thermo_getCp_R)

    @property
    def activities(self) -> _Array:
        """
        Array of nondimensional activities. Returns either molar or molal
        activities depending on the convention of the thermodynamic model.
        """
        return self._getArray1(thermo_getActivities)

    @property
    def activity_coefficients(self) -> _Array:
        """
        Array of nondimensional, molar activity coefficients.
        """
        return self._getArray1(thermo_getActivityCoefficients)

    ######## Miscellaneous properties ########
    @property
    def isothermal_compressibility(self) -> float:
        """Isothermal compressibility [1/Pa]."""
        return self.thermo.isothermalCompressibility()

    @property
    def thermal_expansion_coeff(self) -> float:
        """Thermal expansion coefficient [1/K]."""
        return self.thermo.thermalExpansionCoeff()

    @property
    def internal_pressure(self) -> float:
        """
        Internal pressure [Pa].

        .. versionadded:: 4.0
        """
        return self.thermo.internalPressure()

    @property
    def sound_speed(self) -> float:
        """Speed of sound [m/s]."""
        return self.thermo.soundSpeed()

    @property
    def min_temp(self) -> float:
        """
        Minimum temperature for which the thermodynamic data for the phase are
        valid.
        """
        return self.thermo.minTemp()

    @property
    def max_temp(self) -> float:
        """
        Maximum temperature for which the thermodynamic data for the phase are
        valid.
        """
        return self.thermo.maxTemp()

    @property
    def enforce_temperature_limits(self) -> bool:
        """
        Get/set whether temperature limits are enforced in iterative solvers.

        When this option is disabled, property-pair setters and equilibrium
        solvers may extrapolate beyond the nominal valid temperature range of
        the thermodynamic data. Methods that converge outside this range should
        issue a warning.

        .. versionadded:: 4.0
        """
        return self.thermo.temperatureLimitsEnforced()

    @enforce_temperature_limits.setter
    def enforce_temperature_limits(self, enable: bool) -> None:
        self.thermo.setTemperatureLimitsEnforced(enable)

    @property
    def reference_pressure(self) -> float:
        """Reference state pressure [Pa]."""
        return self.thermo.refPressure()

    @property
    def electric_potential(self) -> float:
        """Get/Set the electric potential [V] for this phase."""
        return self.thermo.electricPotential()

    @electric_potential.setter
    def electric_potential(self, value: cython.double) -> None:
        self.thermo.setElectricPotential(value)

    @property
    def standard_concentration_units(self) -> Units:
        """Get standard concentration units for this phase."""
        units: CxxUnits = self.thermo.standardConcentrationUnits()
        return Units.copy(units)

    # methods for plasma
    @property
    def Te(self) -> float:
        """Get/Set electron Temperature [K].

        Note that the electron temperature must be set before setting the gas
        temperature and pressure/density to properly constrain the pressure.
        """
        return self.thermo.electronTemperature()

    @Te.setter
    def Te(self, value: float) -> None:
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        self.plasma.setElectronTemperature(value)

    @property
    def Pe(self) -> float:
        """Get electron Pressure [Pa]."""
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        return self.plasma.electronPressure()

    @property
    def reduced_electric_field(self) -> float:
        """
        Get/Set the reduced electric field (E/N) [V·m²].

        .. versionadded:: 3.2
        """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        return self.plasma.reducedElectricField()

    @reduced_electric_field.setter
    def reduced_electric_field(self, value: float) -> None:
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        self.plasma.setReducedElectricField(value)

    @property
    def electric_field(self) -> float:
        """
        Get/Set the electric field (E) [V/m].

        This is the absolute electric field strength. It is related to the reduced
        electric field (E/N) through the number density of neutrals.

        .. versionadded:: 3.2
        """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        return self.plasma.electricField()

    @electric_field.setter
    def electric_field(self, value: float) -> None:
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        self.plasma.setElectricField(value)

    def set_discretized_electron_energy_distribution(
        self, levels: _ArrayLike, distribution: _ArrayLike
    ) -> None:
        """
        Set electron energy distribution. When this method is used, electron
        temperature is calculated from the distribution.

        :param levels:
            vector of electron energy levels [eV]
        :param distribution:
            vector of distribution
        """
        if not self._enable_plasma:
            raise TypeError('This method is invalid for '
                            f'thermo model: {self.thermo_model}.')
        # check length
        if (len(levels) != len(distribution)):
            raise ValueError('Length of levels and distribution are different')

        data_levels = np.ascontiguousarray(levels, dtype=np.double)
        data_dist = np.ascontiguousarray(distribution, dtype=np.double)
        cdata_levels: cython.double[::1] = data_levels
        cdata_dist: cython.double[::1] = data_dist
        self.plasma.setDiscretizedElectronEnergyDist(
            span[cython.double](cython.address(cdata_levels[0]),
                                cython.cast(cython.size_t, data_levels.size)),
            span[cython.double](cython.address(cdata_dist[0]),
                                cython.cast(cython.size_t, data_dist.size)))

    @property
    def mean_temperature(self) -> float:
        """Get the mean temperature of the plasma [K].
        This is a mole-weighted average of the electron and heavy species temperatures.

        .. versionadded:: 4.0
        """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        return self.plasma.meanTemperature()

    def update_electron_energy_distribution(self) -> None:
        """
        Update the electron energy distribution function to account for changes in
        composition, temperature, pressure, or electric field strength.

        .. versionadded:: 3.2
        """
        if not self._enable_plasma:
            raise TypeError('This method is invalid for '
                            f'thermo model: {self.thermo_model}.')
        self.plasma.updateElectronEnergyDistribution()

    @property
    def n_electron_energy_levels(self) -> int:
        """ Number of electron energy levels """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        return self.plasma.nElectronEnergyLevels()

    @property
    def electron_energy_levels(self) -> _Array:
        """ Electron energy levels [eV]"""
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        data = np.empty(self.n_electron_energy_levels)
        cdata: cython.double[::1] = data
        self.plasma.getElectronEnergyLevels(span[cython.double](
            cython.address(cdata[0]), cython.cast(cython.size_t, data.size)))
        return data

    @electron_energy_levels.setter
    def electron_energy_levels(self, levels: _Array) -> None:
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        data = np.ascontiguousarray(levels, dtype=np.double)
        cdata: cython.double[::1] = data
        self.plasma.setElectronEnergyLevels(span[cython.double](
            cython.address(cdata[0]), cython.cast(cython.size_t, data.size)))

    @property
    def electron_energy_distribution(self) -> _Array:
        """ Electron energy distribution """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        data = np.empty(self.n_electron_energy_levels)
        cdata: cython.double[::1] = data
        self.plasma.getElectronEnergyDistribution(span[cython.double](
            cython.address(cdata[0]), cython.cast(cython.size_t, data.size)))
        return data

    @property
    def isotropic_shape_factor(self) -> float:
        """ Shape factor of isotropic-velocity distribution for electron energy """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        return self.plasma.isotropicShapeFactor()

    @isotropic_shape_factor.setter
    def isotropic_shape_factor(self, x: float) -> None:
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        self.plasma.setIsotropicShapeFactor(x)

    @property
    def electron_energy_distribution_type(self) -> str:
        """ Electron energy distribution type """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        return pystr(self.plasma.electronEnergyDistributionType())

    @electron_energy_distribution_type.setter
    def electron_energy_distribution_type(self, distribution_type: _Str) -> None:
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        self.plasma.setElectronEnergyDistributionType(stringify(distribution_type))

    @property
    def mean_electron_energy(self) -> float:
        """ Mean electron energy [eV] """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        return self.plasma.meanElectronEnergy()

    @mean_electron_energy.setter
    def mean_electron_energy(self, energy: cython.double) -> None:
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        self.plasma.setMeanElectronEnergy(energy)

    @property
    def quadrature_method(self) -> _QuadratureMethod:
        """ Quadrature method """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        return pystr(self.plasma.quadratureMethod())

    @quadrature_method.setter
    def quadrature_method(self, method: _QuadratureMethod) -> None:
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        self.plasma.setQuadratureMethod(stringify(method))

    @property
    def normalize_electron_energy_distribution_enabled(self) -> bool:
        """ Automatically normalize electron energy distribution """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        return self.plasma.normalizeElectronEnergyDistEnabled()

    @normalize_electron_energy_distribution_enabled.setter
    def normalize_electron_energy_distribution_enabled(self, enable: bool) -> None:
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        self.plasma.enableNormalizeElectronEnergyDist(enable)

    @property
    def electron_species_name(self) -> str:
        """ Electron species name """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        return pystr(self.plasma.electronSpeciesName())

    @property
    def elastic_power_loss(self) -> float:
        """
        Elastic power loss (W/m³)

        .. versionadded:: 3.2
        """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        return self.plasma.elasticPowerLoss()

    @property
    def electron_mobility(self):
        """
        Electron mobility [m²/V/s]

        .. versionadded:: 4.0
        """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)
        return self.plasma.electronMobility()

    def set_electron_energy_distribution_parameters(self, params):
        """
        Set parameters for the electron energy distribution of a plasma phase.

        The argument is a mapping using the same keys as the
        ``electron-energy-distribution`` YAML entry. The mapping must contain
        the key ``type``. Supported values are ``isotropic``, ``discretized``,
        and ``Boltzmann-two-term``.

        Examples
        --------
        Isotropic distribution::

            gas.set_electron_energy_distribution_parameters({
                "type": "isotropic",
                "shape-factor": 2.0,
                "mean-electron-energy": "1.0 eV",
                "energy-levels": [0.0, 0.1, 1.0, 10.0],
            })

        Discretized distribution::

            gas.set_electron_energy_distribution_parameters({
                "type": "discretized",
                "energy-levels": [0.0, 0.1, 1.0, 10.0],
                "distribution": [0.0, 0.2, 0.7, 0.01],
                "normalize": False,
            })

        Boltzmann two-term distribution with a generated grid::

            gas.set_electron_energy_distribution_parameters({
                "type": "Boltzmann-two-term",
                "initial-max-energy-level": "60 eV",
                "grid-cell-count": 301,
                "energy-level-spacing": "linear",
                "reduced-field-threshold-before-Maxwellian": "1.0 Td",
            })

        Boltzmann two-term distribution with an explicit grid::

            gas.set_electron_energy_distribution_parameters({
                "type": "Boltzmann-two-term",
                "energy-levels": [0.0, 0.1, 1.0, 10.0],
                "reduced-field-threshold-before-Maxwellian": "1.0 Td",
            })

        Boltzmann two-term distribution with grid adaptation::

            gas.set_electron_energy_distribution_parameters({
                "type": "Boltzmann-two-term",
                "initial-max-energy-level": "60 eV",
                "grid-cell-count": 301,
                "energy-grid-adaptation": {
                    "enabled": True,
                    "min-decay-decades": 10.0,
                    "max-decay-decades": 12.0,
                    "update-factor": 0.1,
                    "max-iterations": 1000,
                    "Maxwellian-reset": true
                },
            })

        Changing the electron energy distribution model or grid invalidates the
        previously stored electron energy distribution.

        .. versionadded:: 4.0
        """
        if not self._enable_plasma:
            raise ThermoModelMethodError(self.thermo_model)

        any_map: CxxAnyMap = py_to_anymap(params)
        self.plasma.setElectronEnergyDistributionParameters(any_map)


@cython.cclass
class InterfacePhase(ThermoPhase):
    """ A class representing a surface, edge phase """
    def __cinit__(self, *args, **kwargs):
        if not kwargs.get("init", True):
            return
        if not dynamic_cast[CxxSurfPhasePtr](self.thermo):
            raise TypeError('Underlying ThermoPhase object is of the wrong type.')
        self.surf = cython.cast(cython.pointer(CxxSurfPhase), self.thermo)

    @property
    def adjacent(self) -> dict[str, _Solution]:
        """
        A dictionary containing higher-dimensional phases adjacent to this interface,
        for example bulk phases adjacent to a surface.
        """
        return self._adjacent

    @property
    def site_density(self) -> float:
        """
        Get/Set the site density. [kmol/m²] for surface phases; [kmol/m] for
        edge phases.
        """
        return self.surf.siteDensity()

    @site_density.setter
    def site_density(self, value: cython.double) -> None:
        self.surf.setSiteDensity(value)

    @property
    def coverages(self) -> _Array:
        """Get/Set the fraction of sites covered by each species."""
        data = np.empty(self.n_species)
        cdata: cython.double[::1] = data
        self.surf.getCoverages(span[cython.double](
            cython.address(cdata[0]), cython.cast(cython.size_t, data.size)))
        if self._selected_species.size:
            return data[self._selected_species]
        else:
            return data

    @coverages.setter
    def coverages(self, theta: _CompositionLike) -> None:
        if isinstance(theta, (dict, str, bytes)):
            self.surf.setCoveragesByName(comp_map(theta))
            return

        if len(theta) != self.n_species:
            raise ValueError("Array has incorrect length."
                " Got {}, expected {}".format(len(theta), self.n_species))
        data = np.ascontiguousarray(theta, dtype=np.double)
        cdata: cython.double[::1] = data
        self.surf.setCoverages(span[cython.double](
            cython.address(cdata[0]), cython.cast(cython.size_t, data.size)))

    def set_unnormalized_coverages(self, cov: _ArrayLike) -> None:
        """
        Set the surface coverages without normalizing to force sum(cov) == 1.0.
        Useful primarily when calculating derivatives with respect to cov[k] by
        finite difference.
        """
        if len(cov) == self.n_species:
            data = np.ascontiguousarray(cov, dtype=np.double)
        else:
            raise ValueError("Array has incorrect length."
                 " Got {}, expected {}.".format(len(cov), self.n_species))
        cdata: cython.double[::1] = data
        self.surf.setCoveragesNoNorm(span[cython.double](
            cython.address(cdata[0]), cython.cast(cython.size_t, data.size)))


@cython.cclass
class PureFluid(ThermoPhase):
    """
    A pure substance that can  be a gas, a liquid, a mixed gas-liquid fluid,
    or a fluid beyond its critical point.
    """

    @property
    def Q(self) -> float:
        """
        Get/Set vapor fraction (quality). Can be set only when in the two-phase
        region.
        """
        return self.thermo.vaporFraction()

    @Q.setter
    def Q(self, Q: float) -> None:
        if (self.P >= self.critical_pressure or
            abs(self.P-self.P_sat)/self.P > 1e-4):
            raise ValueError('Cannot set vapor quality outside the '
                             'two-phase region')
        self.thermo.setState_Psat(self.P, Q)

    @property
    def TQ(self) -> tuple[float, float]:
        """Get/Set the temperature [K] and vapor fraction of a two-phase state."""
        return self.T, self.Q

    @TQ.setter
    def TQ(self, values: _State2Setter) -> None:
        T = values[0] if values[0] is not None else self.T
        Q = values[1] if values[1] is not None else self.Q
        self.thermo.setState_Tsat(T, Q)

    @property
    def PQ(self) -> tuple[float, float]:
        """Get/Set the pressure [Pa] and vapor fraction of a two-phase state."""
        return self.P, self.Q

    @PQ.setter
    def PQ(self, values: _State2Setter) -> None:
        P = values[0] if values[0] is not None else self.P
        Q = values[1] if values[1] is not None else self.Q
        self.thermo.setState_Psat(P, Q)

    @property
    def ST(self) -> tuple[float, float]:
        """Get/Set the entropy [J/kg/K] and temperature [K] of a PureFluid."""
        return self.s, self.T

    @ST.setter
    def ST(self, values: _State2Setter) -> None:
        S = values[0] if values[0] is not None else self.s
        T = values[1] if values[1] is not None else self.T
        self.thermo.setState_ST(S / self._mass_factor(), T)

    @property
    def TV(self) -> tuple[float, float]:
        """
        Get/Set the temperature [K] and specific volume [m³/kg] of a PureFluid.
        """
        return self.T, self.v

    @TV.setter
    def TV(self, values: _State2Setter) -> None:
        T = values[0] if values[0] is not None else self.T
        V = values[1] if values[1] is not None else self.v
        self.thermo.setState_TV(T, V / self._mass_factor())

    @property
    def PV(self) -> tuple[float, float]:
        """
        Get/Set the pressure [Pa] and specific volume [m³/kg] of a PureFluid.
        """
        return self.P, self.v

    @PV.setter
    def PV(self, values: _State2Setter) -> None:
        P = values[0] if values[0] is not None else self.P
        V = values[1] if values[1] is not None else self.v
        self.thermo.setState_PV(P, V / self._mass_factor())

    @property
    def UP(self) -> tuple[float, float]:
        """
        Get/Set the specific internal energy [J/kg] and the
        pressure [Pa] of a PureFluid.
        """
        return self.u, self.P

    @UP.setter
    def UP(self, values: _State2Setter) -> None:
        U = values[0] if values[0] is not None else self.u
        P = values[1] if values[1] is not None else self.P
        self.thermo.setState_UP(U / self._mass_factor(), P)

    @property
    def VH(self) -> tuple[float, float]:
        """
        Get/Set the specific volume [m³/kg] and the specific
        enthalpy [J/kg] of a PureFluid.
        """
        return self.v, self.h

    @VH.setter
    def VH(self, values: _State2Setter) -> None:
        V = values[0] if values[0] is not None else self.v
        H = values[1] if values[1] is not None else self.h
        self.thermo.setState_VH(V/self._mass_factor(), H/self._mass_factor())

    @property
    def TH(self) -> tuple[float, float]:
        """
        Get/Set the temperature [K] and the specific enthalpy [J/kg]
        of a PureFluid.
        """
        return self.T, self.h

    @TH.setter
    def TH(self, values: _State2Setter) -> None:
        T = values[0] if values[0] is not None else self.T
        H = values[1] if values[1] is not None else self.h
        self.thermo.setState_TH(T, H / self._mass_factor())

    @property
    def SH(self) -> tuple[float, float]:
        """
        Get/Set the specific entropy [J/kg/K] and the specific
        enthalpy [J/kg] of a PureFluid.
        """
        return self.s, self.h

    @SH.setter
    def SH(self, values: _State2Setter) -> None:
        S = values[0] if values[0] is not None else self.s
        H = values[1] if values[1] is not None else self.h
        self.thermo.setState_SH(S/self._mass_factor(), H/self._mass_factor())

    @property
    def TDQ(self) -> tuple[float, float, float]:
        """
        Get the temperature [K], density [kg/m³ or kmol/m³], and vapor fraction.
        """
        return self.T, self.density, self.Q

    @property
    def TPQ(self) -> tuple[float, float, float]:
        """
        Get/Set the temperature [K], pressure [Pa], and vapor fraction of a
        PureFluid.

        An Exception is raised if the thermodynamic state is not consistent.
        """
        return self.T, self.P, self.Q

    @TPQ.setter
    def TPQ(self, values: _TPQSetter) -> None:
        T = values[0] if values[0] is not None else self.T
        P = values[1] if values[1] is not None else self.P
        Q = values[2] if values[2] is not None else self.Q
        self.thermo.setState_TPQ(T, P, Q)

    @property
    def UVQ(self) -> tuple[float, float, float]:
        """
        Get the internal energy [J/kg or J/kmol], specific volume
        [m³/kg or m³/kmol], and vapor fraction.
        """
        return self.u, self.v, self.Q

    @property
    def DPQ(self) -> tuple[float, float, float]:
        """Get the density [kg/m³], pressure [Pa], and vapor fraction."""
        return self.density, self.P, self.Q

    @property
    def HPQ(self) -> tuple[float, float, float]:
        """
        Get the enthalpy [J/kg or J/kmol], pressure [Pa] and vapor fraction.
        """
        return self.h, self.P, self.Q

    @property
    def SPQ(self) -> tuple[float, float, float]:
        """
        Get the entropy [J/kg/K or J/kmol/K], pressure [Pa], and vapor fraction.
        """
        return self.s, self.P, self.Q

    @property
    def SVQ(self) -> tuple[float, float, float]:
        """
        Get the entropy [J/kg/K or J/kmol/K], specific volume [m³/kg or
        m³/kmol], and vapor fraction.
        """
        return self.s, self.v, self.Q


class Element:
    """
    An element or a named isotope defined in Cantera.

    Class `Element` gets data for the elements and isotopes defined in
    :ct:`Elements.cpp`. This class can be used in two ways. The
    first way is to get information about all of the elements stored in
    Cantera. The three attributes `num_elements_defined`,
    `element_symbols`, and `element_names` can be accessed by::

        >>> ct.Element.num_elements_defined
        >>> ct.Element.element_symbols
        >>> ct.Element.element_names

    Otherwise, if the class `Element` is called with an argument, it
    stores the data about that particular element. For example::

        >>> ar_sym = ct.Element('Ar')
        >>> ar_name = ct.Element('argon')
        >>> ar_num = ct.Element(18)

    would all create instances with the information for argon. The
    available argument options to create an instance of the `Element`
    class with the element information are the `name`, `symbol`, and
    `atomic_number`. Once an instance of the class is made, the `name`,
    `atomic_number`, `symbol`, and atomic `weight` can be accessed as
    attributes of the instance of the `Element` class.

        >>> ar_sym.name
        'argon'
        >>> ar_sym.weight
        39.948
        >>> ar_sym.atomic_number
        18
        >>> ar_sym.symbol
        'Ar'

    The elements available are listed below, in the `element_symbols`
    and `element_names` attribute documentation.
    """

    #: The number of named elements (not isotopes) defined in Cantera
    num_elements_defined: int = numElementsDefined()

    #: A list of the symbols of all the elements (not isotopes) defined in Cantera
    element_symbols: tuple[str, ...] = tuple(pystr(s) for s in elementSymbols())

    #: A list of the names of all the elements (not isotopes) defined in Cantera
    element_names: tuple[str, ...] = tuple(pystr(n) for n in elementNames())

    def __init__(self, arg: str | int) -> None:
        if isinstance(arg, (str, bytes)):
            try:
                # Assume the argument is the element symbol and try to get the name
                self._name = pystr(getElementName(stringify(arg)))
            except CanteraError:
                # If getting the name failed, the argument must be the name
                self._symbol = pystr(getElementSymbol(stringify(arg)))
                self._name = arg.lower()
            else:
                self._symbol = arg

            self._atomic_number = getAtomicNumber(stringify(arg))
            self._weight = getElementWeight(stringify(arg))
        elif isinstance(arg, int):
            self._atomic_number = arg
            self._name = pystr(getElementName(cython.cast(cython.int, arg)))
            self._symbol = pystr(getElementSymbol(cython.cast(cython.int, arg)))
            self._weight = getElementWeight(cython.cast(cython.int, arg))
        else:
            raise TypeError('The input argument to Element must be a string '
                            'or an integer')

    @property
    def name(self) -> str:
        """The name of the element or isotope."""
        return self._name

    @property
    def atomic_number(self) -> int:
        """The atomic number of the element or isotope."""
        return self._atomic_number

    @property
    def symbol(self) -> str:
        """The symbol of the element or isotope."""
        return self._symbol

    @property
    def weight(self) -> float:
        """The atomic weight of the element or isotope."""
        return self._weight
