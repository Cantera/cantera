# This file is part of Cantera. See License.txt in the top-level directory or
# at https://cantera.org/license.txt for license and copyright information.

# distutils: language = c++
# cython: language_level=3
# pyright: reportMissingImports=false, reportAttributeAccessIssue=false
# pyright: reportUndefinedVariable=false, reportUnboundVariable=false
# pyright: reportInvalidTypeArguments=false, reportAssignmentType=false
# pyright: reportIndexIssue=false, reportInvalidTypeForm=false

import numpy as np
from pathlib import PurePath as _PurePath, Path as _Path
from shutil import get_terminal_size as _get_terminal_size
from collections.abc import Sequence as _Sequence, Iterable as _Iterable
from typing import (Any as _Any, Literal as _Literal, TypeAlias as _TypeAlias,
                    TypedDict as _TypedDict, overload as _overload, TYPE_CHECKING)
from typing_extensions import Never as _Never, Self as _Self
import warnings

if TYPE_CHECKING:
    from .thermo import (Species as _Species, ThermoPhase as _ThermoPhase,
                         _ThermoType)
    from .reaction import Reaction as _Reaction
    from .kinetics import _KineticsType
    from .transport import _TransportModel
    from .units import UnitSystem as _UnitSystem, _UnitDict

import cython
import cython.cimports.numpy as cnp
from cython.cimports.libcpp.memory import static_pointer_cast
from cython.cimports.cantera.thermo import (
    ThermoPhase, InterfacePhase, Species, CxxSurfPhase)
from cython.cimports.cantera.kinetics import Kinetics
from cython.cimports.cantera.transport import Transport
from cython.cimports.cantera.reaction import Reaction, CustomRate, ExtensibleRate
from cython.cimports.cantera._utils import (
    stringify, pystr, anymap_to_py, py_to_anymap,
    anyvalue_to_python, python_to_anyvalue, AnyMapFromYamlString)
from cython.cimports.cantera.delegator import pyOverride, CxxPythonHandle
from cython.cimports.cantera._delegate_callbacks import callback_v
from cython.cimports.cantera.yamlwriter import YamlWriter

from ._types import (Array as _Array, ArrayLike as _ArrayLike, Basis as _Basis,
                     CompressionLevel as _CompressionLevel)

_CxxSurfPhasePtr = cython.typedef(cython.pointer(CxxSurfPhase))

# Alias to prevent Cython from rejecting numpy.str_ for functions that take str
# arguments.
_Str: _TypeAlias = str

_SortingType: _TypeAlias = _Literal["alphabetical", "molar-mass"] | None

_YamlHeader = _TypedDict(
    "_YamlHeader",
    {
        "description": str,
        "generator": str,
        "input-files": list[str],
        "cantera-version": str,
        "git-commit": str,
        "date": str,
    },
    total=False,
)


@cython.cclass
class _SolutionBase:
    """
    Class _SolutionBase is a common base class for the `ThermoPhase`, `Kinetics`, and
    `Transport` classes. Its methods are available for all
    `Solution <cantera.Solution>`, `Interface <cantera.Interface>`,
    `PureFluid <cantera.PureFluid>`, `Quantity <cantera.Quantity>`, and
    `SolutionArray <cantera.SolutionArray>` objects
    as well.
    """
    def __cinit__(self, infile='', name='', adjacent=(), *, origin=None,
                  yaml=None, thermo=None, species=(),
                  kinetics=None, reactions=(), init=True, **kwargs):
        if not isinstance(infile, (str, _PurePath)):
            raise TypeError("Invalid object type: expected a 'str' or path object for "
                            "parameter 'infile', but received "
                            f"{type(infile).__name__!r}.")

        self._references = None
        # run instantiation only if valid sources are specified
        if origin or infile or yaml or (thermo and species):

            self._cinit(infile=infile, name=name, adjacent=adjacent, origin=origin,
                        yaml=yaml, thermo=thermo, species=species, kinetics=kinetics,
                        reactions=reactions, **kwargs)
            return
        elif not init:
            return
        elif any([infile, adjacent, origin, yaml, thermo, species, kinetics, reactions,
                  kwargs]):
            raise ValueError("Arguments are insufficient to define a phase")

        cxx_soln: shared_ptr[CxxSolution] = CxxNewSolution()
        cxx_soln.get().setSource(stringify("none"))
        cxx_soln.get().setThermo(newThermoModel(stringify("none")))
        cxx_soln.get().setKinetics(newKinetics(stringify("none")))
        cxx_soln.get().setTransportModel(stringify("none"))
        _assign_Solution(self, cxx_soln, True)
        self._selected_species = np.ndarray(0, dtype=np.intp)

    def _cinit(self, infile="", name="", adjacent=(), origin=None, yaml=None,
               thermo=None, species=(), kinetics=None, reactions=(), **kwargs):
        # Shallow copy of an existing Solution (for slicing support)
        other: _SolutionBase
        if origin is not None:
            other = cython.cast(_SolutionBase, origin, typecheck=True)
            _assign_Solution(self, other._base, False, weak=False, hold=False)
            # The shared C++ Solution holds a borrowed pointer to the original Python
            # object, so that object needs to outlive any slices
            self.parent = other.parent if other.parent is not None else other
            self.thermo_basis = other.thermo_basis
            self._selected_species = other._selected_species.copy()
            self._adjacent = other._adjacent
            return

        if isinstance(infile, _PurePath):
            infile = str(infile)

        # Transport model: "" is a sentinel value to use the default model
        transport = kwargs.get("transport_model", "default")

        if infile or yaml:
            # Parse YAML input
            self._init_yaml(infile, name, adjacent, yaml, transport)
        else:
            # Assign base and set managers
            _assign_Solution(self, CxxNewSolution(), True)
            self._init_parts(thermo, species, kinetics, transport, adjacent, reactions)

        self._selected_species = np.ndarray(0, dtype=np.intp)

    def __init__(
        self,
        infile: _Path | str = "",
        name: str = "",
        adjacent: _Sequence[_ThermoPhase] = (),
        *,
        origin: _SolutionBase | None = None,
        yaml: str | None = None,
        thermo: str | None = None,
        species: _Sequence[_Species] | None = (),
        kinetics: str | None = None,
        reactions: _Sequence[_Reaction] | None = (),
        init: bool = True,
        **kwargs: _Any,
    ) -> None:
        if isinstance(self, Transport) and init:
            assert self.transport is not cython.NULL

        if name:
            self.name = name

    def __del__(self):
        shared: shared_ptr[CxxSolution] = self.weak_base.lock()
        if shared:
            shared.get().removeChangedCallback(
                cython.cast(cython.pointer(PyObject), self))

    @property
    def name(self) -> str:
        """
        The name assigned to this object. The default value corresponds
        to the YAML input file phase entry.
        """
        return pystr(self.base.name())

    @name.setter
    def name(self, name: str) -> None:
        self.base.setName(stringify(name))

    @property
    def source(self) -> str:
        """
        The source of this object (such as a file name).
        """
        return pystr(self.base.source())

    @property
    def composite(
        self,
    ) -> tuple[_ThermoType | None, _KineticsType | None, _TransportModel | None]:
        """
        Returns tuple of thermo/kinetics/transport models associated with
        this SolutionBase object.
        """
        thermo = None if self.thermo == cython.NULL \
            else pystr(self.thermo.type())
        kinetics = None if self.kinetics == cython.NULL \
            else pystr(self.kinetics.kineticsType())
        transport = None if self.transport == cython.NULL \
            else pystr(self.transport.transportModel())

        return thermo, kinetics, transport

    def _init_yaml(self, infile, name, adjacent, source, transport):
        """
        Instantiate a set of new Cantera C++ objects from a YAML phase definition
        """

        # Adjacent bulk phases for a surface phase
        adjacent_solns: vector[shared_ptr[CxxSolution]]
        adjacent_names: vector[string]
        for phase in adjacent:
            if isinstance(phase, ThermoPhase):
                adjacent_solns.push_back(cython.cast(_SolutionBase, phase)._base)
            elif isinstance(phase, str):
                adjacent_names.push_back(stringify(phase))
            else:
                raise TypeError("Adjacent phases must be specified as either "
                                "ThermoPhase objects or as string names")
        if adjacent_solns.size() and adjacent_names.size():
            raise TypeError("Cannot mix ThermoPhase objects and phase names")

        if transport is None or not isinstance(self, Transport):
            transport = "none"
        cxx_transport: string = stringify(transport)

        # Parse input in C++
        root: CxxAnyMap
        phaseNode: CxxAnyMap
        soln: shared_ptr[CxxSolution]
        if infile:
            if isinstance(self, InterfacePhase) and adjacent_names.size():
                soln = newInterface(stringify(infile), stringify(name), adjacent_names)
            else:
                soln = newSolution(
                    stringify(infile), stringify(name), cxx_transport, adjacent_solns)
        elif source:
            root = AnyMapFromYamlString(stringify(source))
            phaseNode = root[stringify("phases")].getMapWhere(
                stringify("name"), stringify(name))
            if isinstance(self, InterfacePhase) and adjacent_names.size():
                raise NotImplementedError(
                    "When defining a phase from a YAML string definition, use the "
                    "'adjacent-phases' key to declare the adjacent phases instead of "
                    "the 'adjacent' argument to 'Interface'."
                )
            else:
                soln = newSolution(phaseNode, root, cxx_transport, adjacent_solns)

        if adjacent_solns.size():
            self._adjacent = {}
            for phase in adjacent:
                self._adjacent[phase.name] = phase
            reset_adjacent = False
        else:
            reset_adjacent = True

        # Thermo
        if not isinstance(self, ThermoPhase):
            msg = ("Cannot instantiate a standalone '{}' object; use "
                   "'Solution' instead").format(type(self).__name__)
            raise NotImplementedError(msg)

        # Kinetics
        if not isinstance(self, Kinetics):
            soln.get().setKinetics(newKinetics(stringify("none")))

        # Transport
        if not isinstance(self, Transport):
            soln.get().setTransportModel(stringify("none"))

        _assign_Solution(self, soln, reset_adjacent)

    def _init_parts(self, thermo, species, kinetics, transport, adjacent, reactions):
        """
        Instantiate a set of new Cantera C++ objects based on a string defining
        the model type and a list of Species objects.
        """
        self.base.setSource(stringify("custom parts"))
        self.base.setThermo(newThermoModel(stringify(thermo)))
        self.thermo = self.base.thermo().get()

        self.thermo.addUndefinedElements()
        S: Species
        for S in species:
            self.thermo.addSpecies(S._species)
        self.thermo.initThermo()

        if not kinetics:
            kinetics = "none"

        phase: ThermoPhase
        reaction: Reaction
        if isinstance(self, Kinetics):
            self.base.setKinetics(newKinetics(stringify(kinetics)))
            self.kinetics = self.base.kinetics().get()
            self.kinetics.addThermo(self.base.thermo())
            for phase in adjacent:
                # adjacent bulk phases for a surface phase
                self.kinetics.addThermo(phase.base.thermo())
            self.kinetics.init()
            self.kinetics.skipUndeclaredThirdBodies(True)
            for reaction in reactions:
                self.kinetics.addReaction(reaction._reaction, False)
                if isinstance(reaction.rate, (CustomRate, ExtensibleRate)):
                    # prevent premature garbage collection
                    self._custom_rates.append(reaction.rate)
            self.kinetics.resizeReactions()

        if isinstance(self, Transport):
            self.base.setTransportModel(stringify(transport))
            self.transport = self.base.transport().get()

    @property
    def input_data(
        self,
    ) -> dict[str, str | list[str] | dict[str, float | dict[str, float]]]:
        """
        Get input data corresponding to the current state of this Solution,
        along with any user-specified data provided with its input (YAML)
        definition.
        """
        return anymap_to_py(self.base.parameters(True))

    @property
    def input_header(self) -> _YamlHeader:
        """
        Retrieve input header data not associated with the current state of this
        Solution, which corresponds to fields at the root level of the YAML input
        that are not required for the instantiation of Cantera objects.
        """
        return anymap_to_py(self.base.header())

    def update_user_data(self, data: dict[str, _Any]) -> None:
        """
        Add the contents of the provided `dict` as additional fields when generating
        YAML phase definition files with `write_yaml` or in the data returned by
        `input_data`. Existing keys with matching names are overwritten.
        """
        self.thermo.input().update(py_to_anymap(data), False)

    def clear_user_data(self) -> None:
        """
        Clear all saved input data, so that the data given by `input_data` or
        `write_yaml` will only include values generated by Cantera based on the
        current object state.
        """
        self.thermo.input().clear()

    def update_user_header(self, data: dict[str, str | list[str]]) -> None:
        """
        Add the contents of the provided `dict` as additional top-level YAML fields
        when generating files with `write_yaml` or in the data returned by
        `input_header`. Existing keys with matching names are overwritten.
        """
        self.base.header().update(py_to_anymap(data), False)

    def clear_user_header(self) -> None:
        """
        Clear all saved header data, so that the data given by `input_header` or
        `write_yaml` will only include values generated by Cantera based on the
        current object state.
        """
        self.base.header().clear()

    @_overload
    def write_yaml(
        self,
        filename: None = None,
        phases: _Sequence[_ThermoPhase] | _ThermoPhase | None = None,
        units: _UnitSystem | _UnitDict | None = None,
        precision: int | None = None,
        skip_user_defined: bool | None = None,
        header: bool = True,
    ) -> str: ...
    @_overload
    def write_yaml(
        self,
        filename: str | _Path,
        phases: _Sequence[_ThermoPhase] | _ThermoPhase | None = None,
        units: _UnitSystem | _UnitDict | None = None,
        precision: int | None = None,
        skip_user_defined: bool | None = None,
        header: bool = True,
    ) -> None: ...
    def write_yaml(self, filename=None, phases=None, units=None, precision=None,
                   skip_user_defined=None, header=True):
        """
        Write the definition for this phase, any additional phases specified,
        and their species and reactions to the specified file.

        :param filename:
            The name of the output file; if ``None``, a YAML string is returned
        :param phases:
            Additional ThermoPhase / Solution objects to be included in the
            output file
        :param units:
            A `UnitSystem` object or dictionary of the units to be used for
            each dimension.
            See `YamlWriter.output_units <cantera.YamlWriter.output_units>`.
        :param precision:
            For output floating point values, the maximum number of digits to
            the right of the decimal point. The default is 15 digits.
        :param skip_user_defined:
            If `True`, user-defined fields which are not used by Cantera will
            be stripped from the output. These additional contents can also be
            controlled using the `update_user_data` and `clear_user_data` functions.
        :param header:
            If `True`, fields of the `input_header` will be added to the YAML header;
            note that fields name ``generator``, ``cantera-version``, ``git-commit``
            and ``date`` are reserved, which means that any existing data are
            replaced by automatically generated content when the file is written.
        """
        Y = YamlWriter()
        if header:
            Y.set_header(self)
        Y.add_solution(self)
        if phases is not None:
            if isinstance(phases, _SolutionBase):
                # "phases" is just a single phase object
                Y.add_solution(phases)
            else:
                # Assume that "phases" is an iterable
                for phase in phases:
                    Y.add_solution(phase)
        if units is not None:
            Y.output_units = units
        if precision is not None:
            Y.precision = precision
        if skip_user_defined is not None:
            Y.skip_user_defined = skip_user_defined
        if filename is None:
            return Y.to_string()
        Y.to_file(str(filename))

    def write_chemkin(
        self,
        mechanism_path: str | _Path | None = None,
        thermo_path: str | _Path | None = None,
        transport_path: str | _Path | None = None,
        sort_species: _SortingType = None,
        sort_elements: _SortingType = None,
        overwrite: bool = False,
        quiet: bool = False,
    ) -> None:
        """
        Write this `~cantera.Solution` instance to one or more Chemkin-format files.
        See the documentation for `cantera.yaml2ck.convert` for information about the
        arguments to this function.
        """

        from cantera import yaml2ck
        output_paths = yaml2ck.convert(
            self,
            mechanism_path=mechanism_path,
            thermo_path=thermo_path,
            transport_path=transport_path,
            sort_species=sort_species,
            sort_elements=sort_elements,
            overwrite=overwrite,
        )
        if not quiet:
            print(f"Wrote: {output_paths}")

    def __getitem__(
        self, selection: slice | str | int | _Iterable[str | int], /
    ) -> _Self:
        copy = self.__class__(origin=self)
        if isinstance(selection, slice):
            selection = range(selection.start or 0,
                              selection.stop or self.n_species,
                              selection.step or 1)
        copy.selected_species = selection
        return copy

    @property
    def selected_species(self) -> list[int]:
        """
        Get/set the set of species that are included when returning results that have
        a value for each species, such as `species_names <cantera.ThermoPhase.species_names>`,
        `partial_molar_enthalpies <cantera.ThermoPhase.partial_molar_enthalpies>`, or
        `net_production_rates <cantera.Kinetics.net_production_rates>`. The list of
        selected species can be set by name or index. This property returns the
        species by index.::

           >>> gas.selected_species = ["H2", "O2"]
           >>> print(gas.molecular_weights)
           [ 2.016 31.998]

        This method is often used implicitly by using an indexing expression on a
        `Solution` object::

           >>> print(gas["H2", "O2"].molecular_weights)
           [ 2.016 31.998]
        """
        return list(self._selected_species)

    @selected_species.setter
    def selected_species(
        self, species: str | int | _Sequence[str] | _Sequence[int]
    ) -> None:
        if isinstance(species, (str, int)):
            species = (species,)
        selection = [self.species_index(spec) for spec in species]
        self._selected_species = np.array(selection, dtype=np.intp)

    def __getstate__(self):
        """Save complete information of the current phase for pickling."""
        if self.kinetics.nTotalSpecies() > self.thermo.nSpecies():
            raise NotImplementedError(
                "Pickling of Interface objects is not implemented.")
        return self.write_yaml()

    def __setstate__(self, pkl: str) -> None:
        """Restore Solution from pickled information."""
        yml = pkl
        self._cinit(yaml=yml)
        # Unpickling bypasses __init__, which completes initialization of derived
        # classes (for example, ThermoPhase sets up '_references')
        self.__init__(yaml=yml)

    def __copy__(self) -> _Never:
        raise NotImplementedError('Solution object is not copyable')

# These cdef functions are declared as free functions to avoid creating layout
# conflicts with types derived from _SolutionBase
@cython.cfunc
def _assign_Solution(soln: _SolutionBase, cxx_soln: shared_ptr[CxxSolution],
                     reset_adjacent: pybool, weak: pybool = False,
                     hold: pybool = True):
    if not weak:
        # _SolutionBase owns the C++ Solution object by holding the shared_ptr instance
        if soln._base.get() != cython.NULL:
            soln._base.get().removeChangedCallback(
                cython.cast(cython.pointer(PyObject), soln))
        soln._base = cxx_soln
    # Make a raw pointer available for most use cases, where existence of the C++
    # Solution object is assured.
    soln.base = cxx_soln.get()

    # Hold a weak_ptr for use in the _SolutionBase destructor, where the C++
    # object may have already been destroyed depending on ownership.
    soln.weak_base = weak_ptr[CxxSolution](cxx_soln)

    # Use a borrowed pointer to avoid the reference cycle soln -> callback -> soln,
    # which would delay freeing the C++ objects until the next cyclic GC pass. The
    # pointer remains valid because `__del__` unregisters the callback.
    soln_ptr: cython.pointer(PyObject) = cython.cast(cython.pointer(PyObject), soln)

    def assign_pointers():
        s: _SolutionBase = cython.cast(_SolutionBase, soln_ptr)
        s.thermo = s.base.thermo().get()
        s.kinetics = s.base.kinetics().get()
        s.transport = s.base.transport().get()
    assign_pointers()

    soln.base.registerChangedCallback(
        soln_ptr,
        pyOverride(cython.cast(cython.pointer(PyObject), assign_pointers), callback_v))
    # PyOverride only holds a weak reference to the function, so this also needs to be
    # stored on the Python Solution object to have the right lifetime
    soln._soln_changed_callback = assign_pointers

    adj_soln: shared_ptr[CxxSolution]
    if reset_adjacent:
        soln._adjacent = {}
        for i in range(soln.base.nAdjacent()):
            adj_soln = soln.base.adjacent(i)
            name = pystr(adj_soln.get().name())
            soln._adjacent[name] = _wrap_Solution(adj_soln)

    handle: shared_ptr[CxxExternalHandle]
    handle = static_pointer_cast[CxxExternalHandle, CxxPythonHandle](
        make_shared[CxxPythonHandle](
            cython.cast(cython.pointer(PyObject), soln), not weak))
    if hold:
        # Sliced Solution objects should not replace the existing handle
        soln.base.holdExternalHandle(stringify("python"), handle)


@cython.cfunc
def _wrap_Solution(cxx_soln: shared_ptr[CxxSolution]) -> object:
    """
    Wrap an existing Solution object with a Python object of the correct
    derived type.
    """
    # If the Solution already has a Python wrapper, extract that from the stored handle
    handle: cython.pointer(CxxPythonHandle) = (
        dynamic_pointer_cast[CxxPythonHandle, CxxExternalHandle](
            cxx_soln.get().getExternalHandle(stringify("python"))).get())
    if handle != cython.NULL and handle.get() != cython.NULL:
        return cython.cast(_SolutionBase,
                           cython.cast(cython.pointer(PyObject), handle.get()))

    # Need to explicitly import these classes from the non-compiled Python module to
    # make them available inside Cython
    from cantera import Solution, Interface

    if dynamic_cast[_CxxSurfPhasePtr](cxx_soln.get().thermo().get()):
        cls = Interface
    else:
        cls = Solution

    soln: _SolutionBase = cls(init=False)
    _assign_Solution(soln, cxx_soln, True)
    soln._selected_species = np.ndarray(0, dtype=np.intp)

    iface: InterfacePhase
    if isinstance(soln, Interface):
        iface = soln
        iface.surf = cython.cast(cython.pointer(CxxSurfPhase), soln.thermo)
        iface._setup_phase_indices()
    return soln


@cython.cclass
class SolutionArrayBase:
    """
    Class `SolutionArrayBase` serves as an interface between the C++ SolutionArray core
    class and the Python API implementation. While `SolutionArrayBase` holds shape
    information used by the derived user-facing `SolutionArray` API, it uses a flattened
    one-dimensional data structure internally.

        .. warning::

            This class is an experimental part of the Cantera API and
            may be changed or removed without notice.

    .. versionadded:: 3.0
    """
    _phase = None  # type: _SolutionBase | None

    def __cinit__(self, phase: _SolutionBase, shape=(0,),
                  states=None, extra=None, meta=None, init=True):
        if not isinstance(phase, _SolutionBase):
            raise TypeError("Invalid object type: expected a '_SolutionBase' object, "
                            f"but received {type(phase).__name__!r}.")

        size = np.prod(shape)
        cxx_meta: CxxAnyMap
        if meta is not None:
            cxx_meta = py_to_anymap(meta)
        self._base = CxxNewSolutionArray(phase._base, size, cxx_meta)
        self.base = self._base.get()

    def __init__(
        self,
        phase: _SolutionBase,
        shape: int | tuple[int, ...] = (0,),
        states: _ArrayLike | None = None,
        extra: str | _Sequence[str] | dict[str, _ArrayLike] | None = None,
        meta: dict[str, _Any] = {},
        init: bool = True,
    ) -> None:
        pass

    def _share(self, dest: SolutionArrayBase, selected):
        """ Share entries with new `SolutionArrayBase` object. """
        cxx_selected: vector[cython.int]
        for loc in selected:
            cxx_selected.push_back(loc)
        dest._base = self.base.share(cxx_selected)
        dest.base = dest._base.get()
        return dest

    def __repr__(self):
        return self.info(display=False)

    @property
    def size(self) -> int:
        """ The number of elements in the `SolutionArrayBase`. """
        return self.base.size()

    def _api_shape(self) -> tuple[int, ...]:
        """ Retrieve shape information available in C++ core. """
        cxx_shape: vector[cython.long] = self.base.apiShape()
        return tuple(int(dim) for dim in cxx_shape)

    def _set_api_shape(self, shape: _Sequence[int]) -> None:
        """ Pass shape used by derived `SolutionArray` to C++ core. """
        cxx_shape: vector[cython.long]
        for dim in shape:
            cxx_shape.push_back(dim)
        self.base.setApiShape(cxx_shape)

    @_overload
    def info(self, keys: _Sequence[str] | None, rows: int, width: int | None,
             display: _Literal[False]) -> str: ...
    @_overload
    def info(self, keys: _Sequence[str] | None = None, rows: int = 10,
             width: int | None = None, display: _Literal[True] = True) -> None: ...
    def info(self, keys=None, rows=10, width=None, display=True):
        """
        Display or return a concise summary of a `SolutionArray`.

        :param keys: List of components to be displayed; if `None`, all components are
            considered.
        :param rows: Maximum number of rendered rows.
        :param width: Maximum width of rendered output.
        :param display: If `True`, display result (default), otherwise, return a string.

        .. versionchanged:: 3.2

            Added ``display`` parameter.
        """
        cxx_keys: vector[string]
        if keys is not None:
            for key in keys:
                cxx_keys.push_back(stringify(key))
        elif self._phase.selected_species:
            keep = self._phase.species_names
            self._phase.selected_species = []
            names = set(self._phase.species_names)
            self._phase.selected_species = keep
            keep = set(keep)
            for key in self.component_names:
                if key not in names or key in keep:
                    cxx_keys.push_back(stringify(key))
        if width is None:
            try:
                width = _get_terminal_size().columns
            except OSError:
                width = 100

        ret = pystr(self.base.info(cxx_keys, rows, width))
        if not display:
            return ret
        print(ret)

    @property
    def meta(self) -> dict[str, _Any]:
        """
        Dictionary holding information describing the `SolutionArrayBase`.
        """
        return anymap_to_py(self.base.meta())

    @meta.setter
    def meta(self, meta: dict[str, _Any]) -> None:
        if isinstance(meta, dict):
            self.base.setMeta(py_to_anymap(meta))
        else:
            raise TypeError("Metadata needs to be a dictionary.")

    @property
    def extra(self) -> list[str]:
        """ Retrieve ordered list of auxiliary `SolutionArrayBase` components """
        cxx_name: vector[string] = self.base.listExtra()
        out = []
        for item in cxx_name:
            out.append(pystr(item))
        return out

    @property
    def component_names(self) -> list[str]:
        """
        Retrieve ordered list of all `SolutionArrayBase` components (defining
        thermodynamic state or auxiliary `extra` information)
        """
        cxx_data: vector[string] = self.base.componentNames()
        out = []
        for item in cxx_data:
            out.append(pystr(item))
        return out

    def resize(self, size: int | tuple[int, ...]) -> None:
        """ Resize `SolutionArrayBase` to given size """
        self.base.resize(size)

    def _has_component(self, name: _Str) -> bool:
        """ Check whether `SolutionArrayBase` has component """
        return self.base.hasComponent(stringify(name))

    def _get_component(self, name: _Str) -> _Array:
        """ Retrieve `SolutionArrayBase` component by name """
        out = anyvalue_to_python(stringify(""), self.base.getComponent(stringify(name)))
        if out is None:
            return np.empty((0,))
        return np.array(out)

    def _set_component(self, name: _Str, data: _Array) -> None:
        """ Set `SolutionArrayBase` component by name """
        self.base.setComponent(stringify(name), python_to_anyvalue(data))

    def _set_loc(self, loc: cython.int) -> None:
        """
        Set associated `Solution` object to state referenced by location within
        `SolutionArrayBase`.
        """
        return self.base.setLoc(loc)

    def _update_state(self, loc: cython.int) -> None:
        """
        Set state at location within `SolutionArrayBase` to state of associated
        `Solution` object.
        """
        return self.base.updateState(loc)

    def _get_state(self, loc: cython.int) -> _Array:
        """ Retrieve the state vector for a given `SolutionArrayBase` location """
        cxx_data: vector[cython.double] = self.base.getState(loc)
        return np.fromiter(cxx_data, np.double)

    def _set_state(self, loc: cython.int, data: _Array) -> None:
        """ Set the state vector for a given `SolutionArrayBase` location """
        cxx_data: vector[cython.double]
        for item in data:
            cxx_data.push_back(item)
        self.base.setState(loc, cxx_data)

    def _has_extra(self, name: _Str) -> bool:
        """ Check whether `SolutionArrayBase` has extra component """
        return self.base.hasExtra(stringify(name))

    def _add_extra(self, name: _Str, back: bool = True) -> None:
        """ Add component to `SolutionArrayBase` and initialize to default value """
        self.base.addExtra(stringify(name), back)

    def get_auxiliary(self, loc: int) -> "dict[str, _Any]":
        """ Retrieve auxiliary data for a `SolutionArrayBase` location """
        return anymap_to_py(self.base.getAuxiliary(loc))

    def set_auxiliary(self, loc: int, data: "dict[str, _Any]") -> None:
        """ Set auxiliary data for a `SolutionArrayBase` location """
        self.base.setAuxiliary(loc, py_to_anymap(data))

    def _append(self, state: _Array, extra: "dict[str, _Any]") -> None:
        """ Append at end of `SolutionArrayBase` """
        cxx_state: vector[cython.double]
        for item in state:
            cxx_state.push_back(item)
        self.base.append(cxx_state, py_to_anymap(extra))

    def _cxx_save(self, filename: str | _Path, name: str | None, sub: str | None,
                  description: str | None, overwrite: bool,
                  compression: _CompressionLevel, basis: _Basis | None) -> None:
        """ Interface `SolutionArray.save` with C++ core """
        self.base.save(
            stringify(str(filename)), stringify(name), stringify(sub),
            stringify(description), overwrite, compression, stringify(basis))

    def _cxx_restore(
        self, filename: str | _Path, name: str | None, sub: str | None
    ) -> "dict[str, str]":
        """ Interface `SolutionArray.restore` with C++ core """
        header: CxxAnyMap
        header = self.base.restore(
            stringify(str(filename)), stringify(name), stringify(sub))
        return anymap_to_py(header)
