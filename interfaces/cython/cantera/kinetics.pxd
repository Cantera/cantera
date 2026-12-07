# This file is part of Cantera. See License.txt in the top-level directory or
# at https://cantera.org/license.txt for license and copyright information.

#cython: language_level=3
#distutils: language = c++

from .ctcxx cimport *
from .solutionbase cimport *

cdef extern from "cantera/numerics/eigen_sparse.h" namespace "Eigen":
    cdef cppclass CxxSparseMatrix "Eigen::SparseMatrix<double>":
        CxxSparseMatrix()
        size_t nonZeros()
        size_t rows()
        size_t cols()
        size_t outerSize()


cdef extern from "cantera/kinetics/Kinetics.h" namespace "Cantera":
    cdef cppclass CxxReaction "Cantera::Reaction"
    cdef cppclass CxxKinetics "Cantera::Kinetics":
        CxxKinetics()
        string kineticsType()
        int nTotalSpecies()
        int nReactions()
        int nPhases()
        int phaseIndex(string&, cbool) except +translate_exception
        int kineticsSpeciesIndex(int, int)
        int kineticsSpeciesIndex(string) except +translate_exception
        string kineticsSpeciesName(int) except +translate_exception

        CxxThermoPhase& thermo(int)

        void addThermo(shared_ptr[CxxThermoPhase]) except +translate_exception
        void init() except +translate_exception
        void skipUndeclaredThirdBodies(cbool)
        cbool addReaction(shared_ptr[CxxReaction]) except +translate_exception
        cbool addReaction(shared_ptr[CxxReaction], cbool) except +translate_exception
        void modifyReaction(int, shared_ptr[CxxReaction]) except +translate_exception
        void invalidateCache() except +translate_exception
        void resizeReactions()

        shared_ptr[CxxReaction] reaction(size_t) except +translate_exception
        double reactantStoichCoeff(int, int) except +translate_exception
        double productStoichCoeff(int, int) except +translate_exception

        double multiplier(int)
        void setMultiplier(int, double)

        void getDerivativeSettings(CxxAnyMap&) except +translate_exception
        void setDerivativeSettings(CxxAnyMap&) except +translate_exception

        # Kinetics sparse matrices
        CxxSparseMatrix reactantStoichCoeffs() except +translate_exception
        CxxSparseMatrix productStoichCoeffs() except +translate_exception
        CxxSparseMatrix revProductStoichCoeffs() except +translate_exception

        CxxSparseMatrix fwdRatesOfProgress_ddX() except +translate_exception
        CxxSparseMatrix revRatesOfProgress_ddX() except +translate_exception
        CxxSparseMatrix netRatesOfProgress_ddX() except +translate_exception

        CxxSparseMatrix creationRates_ddX() except +translate_exception
        CxxSparseMatrix destructionRates_ddX() except +translate_exception
        CxxSparseMatrix netProductionRates_ddX() except +translate_exception

        CxxSparseMatrix fwdRatesOfProgress_ddCi() except +translate_exception
        CxxSparseMatrix revRatesOfProgress_ddCi() except +translate_exception
        CxxSparseMatrix netRatesOfProgress_ddCi() except +translate_exception

        CxxSparseMatrix creationRates_ddCi() except +translate_exception
        CxxSparseMatrix destructionRates_ddCi() except +translate_exception
        CxxSparseMatrix netProductionRates_ddCi() except +translate_exception


cdef extern from "cantera/kinetics/InterfaceKinetics.h":
    cdef cppclass CxxInterfaceKinetics "Cantera::InterfaceKinetics":
        void advanceCoverages(double, double, double, double, size_t, size_t) except +translate_exception
        void solvePseudoSteadyStateProblem(int) except +translate_exception
        double interfaceCurrent(size_t) except +translate_exception


cdef extern from "cantera/cython/kinetics_utils.h":
    cdef size_t CxxSparseTriplets "sparseTriplets" (CxxSparseMatrix, int*, int*, double*, size_t) except +translate_exception
    cdef void CxxSparseCscData "sparseCscData" (CxxSparseMatrix, double*, int*, int*) except +translate_exception

    # Kinetics matrix snapshots
    CxxSparseMatrix kin_reactantStoichCoeffs(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_productStoichCoeffs(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_revProductStoichCoeffs(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_fwdRatesOfProgress_ddX(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_fwdRatesOfProgress_ddCi(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_revRatesOfProgress_ddX(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_revRatesOfProgress_ddCi(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_netRatesOfProgress_ddX(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_netRatesOfProgress_ddCi(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_creationRates_ddX(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_creationRates_ddCi(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_destructionRates_ddX(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_destructionRates_ddCi(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_netProductionRates_ddX(CxxKinetics*) except +translate_exception
    CxxSparseMatrix kin_netProductionRates_ddCi(CxxKinetics*) except +translate_exception

    # Kinetics per-reaction properties
    cdef void kin_getFwdRatesOfProgress(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getRevRatesOfProgress(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getNetRatesOfProgress(CxxKinetics*, span[double]) except +translate_exception

    cdef void kin_getFwdRateConstants_ddT(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getFwdRateConstants_ddP(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getFwdRateConstants_ddC(CxxKinetics*, span[double]) except +translate_exception

    cdef void kin_getFwdRatesOfProgress_ddT(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getRevRatesOfProgress_ddT(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getNetRatesOfProgress_ddT(CxxKinetics*, span[double]) except +translate_exception

    cdef void kin_getFwdRatesOfProgress_ddP(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getRevRatesOfProgress_ddP(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getNetRatesOfProgress_ddP(CxxKinetics*, span[double]) except +translate_exception

    cdef void kin_getFwdRatesOfProgress_ddC(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getRevRatesOfProgress_ddC(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getNetRatesOfProgress_ddC(CxxKinetics*, span[double]) except +translate_exception

    cdef void kin_getEquilibriumConstants(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getFwdRateConstants(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getRevRateConstants(CxxKinetics*, span[double]) except +translate_exception

    cdef void kin_getDeltaEnthalpy(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getDeltaGibbs(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getDeltaEntropy(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getDeltaSSEnthalpy(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getDeltaSSGibbs(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getDeltaSSEntropy(CxxKinetics*, span[double]) except +translate_exception

    cdef void kin_getThirdBodyConcentrations(CxxKinetics*, span[double]) except +translate_exception

    # Kinetics per-species properties
    cdef void kin_getCreationRates(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getDestructionRates(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getNetProductionRates(CxxKinetics*, span[double]) except +translate_exception

    cdef void kin_getCreationRates_ddT(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getDestructionRates_ddT(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getNetProductionRates_ddT(CxxKinetics*, span[double]) except +translate_exception

    cdef void kin_getCreationRates_ddP(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getDestructionRates_ddP(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getNetProductionRates_ddP(CxxKinetics*, span[double]) except +translate_exception

    cdef void kin_getCreationRates_ddC(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getDestructionRates_ddC(CxxKinetics*, span[double]) except +translate_exception
    cdef void kin_getNetProductionRates_ddC(CxxKinetics*, span[double]) except +translate_exception



ctypedef CxxSparseMatrix (*kineticsMatrixMethod)(CxxKinetics*) except +translate_exception
ctypedef void (*kineticsMethod1d)(CxxKinetics*, span[double]) except +translate_exception
ctypedef CxxSparseMatrix (*kineticsMethodSparse)(CxxKinetics*) except +translate_exception

cdef class Kinetics(_SolutionBase):
    pass

cdef class InterfaceKinetics(Kinetics):
    pass

cdef np.ndarray get_species_array(Kinetics kin, kineticsMethod1d method)
cdef np.ndarray get_reaction_array(Kinetics kin, kineticsMethod1d method)
cdef get_from_sparse(CxxSparseMatrix, int, int)
