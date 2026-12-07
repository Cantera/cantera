# This file is part of Cantera. See License.txt in the top-level directory or
# at https://cantera.org/license.txt for license and copyright information.

#cython: language_level=3
#distutils: language=c++

from libcpp.unordered_map cimport unordered_map
from libcpp.memory cimport unique_ptr, make_unique

from .ctcxx cimport *
from .units cimport UnitSystem as _UnitSystem, Units as _Units, CxxUnits

cdef extern from "cantera/base/AnyMap.h" namespace "Cantera":
    cdef cppclass CxxAnyValue "Cantera::AnyValue"

    cdef cppclass CxxAnyMap "Cantera::AnyMap":
        cppclass Iterator:
            pair[string, CxxAnyValue]& operator*()
            Iterator& operator++()
            cbool operator!=(Iterator&)

        cppclass OrderedIterator:
            pair[string, CxxAnyValue]& operator*()
            OrderedIterator& operator++()
            cbool operator!=(OrderedIterator&)

        cppclass OrderedProxy:
            OrderedIterator begin()
            OrderedIterator end()

        CxxAnyMap()
        Iterator begin()
        Iterator end()
        OrderedProxy ordered() except +translate_exception
        CxxAnyValue& operator[](string) except +translate_exception
        cbool empty()
        cbool hasKey(string)
        void clear()
        void update(CxxAnyMap& other, cbool)
        string keys_str()
        void applyUnits() except +translate_exception
        shared_ptr[CxxUnitSystem] unitsShared()

    cdef cppclass CxxAnyValue "Cantera::AnyValue":
        CxxAnyValue()
        CxxAnyValue& operator=(string) except +translate_exception
        CxxAnyValue& operator=(double) except +translate_exception
        CxxAnyValue& operator=(cbool) except +translate_exception
        CxxAnyValue& operator=(int) except +translate_exception
        CxxAnyValue& operator=(long) except +translate_exception
        CxxAnyValue& operator=(CxxAnyMap) except +translate_exception
        CxxAnyValue& operator=[T](vector[T]) except +translate_exception
        unordered_map[string, CxxAnyMap*] asMap(string) except +translate_exception
        CxxAnyMap& getMapWhere(string, string) except +translate_exception
        void setQuantity(double, string&, cbool) except +translate_exception
        void setQuantity(vector[double]&, string&) except +translate_exception
        void setQuantity(double, CxxUnits&) except +translate_exception
        T& asType "as" [T]() except +translate_exception
        void setKey(string)
        vector[T]& asVector[T]() except +translate_exception
        string type_str()
        cbool empty()
        cbool isType "is" [T]()
        cbool isScalar()

    CxxAnyMap AnyMapFromYamlFile "Cantera::AnyMap::fromYamlFile" (string) except +translate_exception
    CxxAnyMap AnyMapFromYamlString "Cantera::AnyMap::fromYamlString" (string) except +translate_exception


cdef extern from "cantera/base/stringUtils.h" namespace "Cantera":
    cdef Composition parseCompString(string) except +translate_exception


cdef extern from "cantera/base/global.h" namespace "Cantera":
    cdef void CxxAddDataDirectory "Cantera::addDataDirectory" (string)
    cdef string CxxGetDataDirectories "Cantera::getDataDirectories" (string)
    cdef void CxxAppdelete "Cantera::appdelete" ()
    cdef void Cxx_make_deprecation_warnings_fatal "Cantera::make_deprecation_warnings_fatal" ()
    cdef void Cxx_suppress_deprecation_warnings "Cantera::suppress_deprecation_warnings" ()
    cdef void Cxx_suppress_thermo_warnings "Cantera::suppress_thermo_warnings" (cbool)
    cdef void Cxx_use_legacy_rate_constants "Cantera::use_legacy_rate_constants" (cbool)
    cdef string CxxGitCommit "Cantera::gitCommit" ()
    cdef string CxxVersion "Cantera::version" ()
    cdef cbool CxxUsesHDF5 "Cantera::usesHDF5" ()
    cdef cbool CxxDebugModeEnabled "Cantera::debugModeEnabled" ()
    cdef void CxxPrintStackTraceOnSegfault "Cantera::printStackTraceOnSegfault" ()


cdef extern from "cantera/base/ctexceptions.h" namespace "Cantera":
    cdef cppclass CxxCanteraError "Cantera::CanteraError":
        CxxCanteraError()
        @staticmethod
        void setStackTraceDepth(int)


cdef extern from "cantera/cython/utils_utils.h":
    cdef string get_cantera_version_py()
    cdef string get_cantera_git_commit_py()
    cdef string get_sundials_version()

    cdef cppclass CxxPythonLogger "PythonLogger":
        pass

    cdef void CxxSetLogger "setLogger" (unique_ptr[CxxPythonLogger])

cdef class AnyMap(dict):
    cdef void _set_CxxUnitSystem(self, shared_ptr[CxxUnitSystem] units)
    cdef _UnitSystem unitsystem

cdef string stringify(x) except *
cdef pystr(string x)

cdef comp_map_to_dict(Composition m)
cdef Composition comp_map(X) except *

cdef CxxAnyMap py_to_anymap(data, cbool hyphenize=*) except *
cdef anymap_to_py(CxxAnyMap m)

cdef CxxAnyValue python_to_anyvalue(item, name=*) except *
cdef anyvalue_to_python(string name, CxxAnyValue v)

cdef extern from "cantera/cython/OperationGuard.h" namespace "Cantera":
    cdef enum class PythonOperationKind:
        Read
        Write
        Solver
    cdef cppclass PythonOperationGuard:
        cbool tryEnter(PythonOperationKind) except +
        void waitAndEnter(PythonOperationKind) except + nogil
        cbool enterCallback() noexcept
        void leaveCallback() noexcept
        void leave() noexcept

# Export one instance through Cython's module C API to all extension modules.
cdef PythonOperationGuard _operation_guard

cdef inline void enter_operation(PythonOperationKind kind) except *:
    if not _operation_guard.tryEnter(kind):
        with nogil:
            _operation_guard.waitAndEnter(kind)

cdef inline void leave_operation() noexcept:
    _operation_guard.leave()
