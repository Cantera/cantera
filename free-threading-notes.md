# Native Cantera free-threading investigation

Checkout 8ede512e5, Linux x86-64. Investigate what users can safely do with one shared C++ Solution before declaring any Python extension free-threading compatible. Separate three questions: whether the ABI is loadable, whether importing leaves the GIL disabled, and whether overlapping operations on the native object graph are safe. Only the third is tested below. Cantera 3.2.0 already shipped Linux/macOS 3.14t wheels. This checkout generates a Python upper bound of <3.15 in SConstruct and builds both an aggregator and individual Cython extensions. A 3.15t packaging experiment is separate from these native tests.

## Completed: mixture-averaged viscosity

Two std::threads, synchronized once at startup, each make 100 calls to gas->transport()->viscosity(). gri30.yaml / gri30, mixture-averaged, 1100 K, OneAtm, CH4:1,O2:2,N2:7.52. Main thread constructs and sets state before workers start. A separate solution supplies the serial reference (4.42890126456976e-05 Pa s). Relative tolerance 1e-12. No setters in workers.

- Shared, cold: GCC ThreadSanitizer reports read of m_temp in MixTransport::update_T (src/transport/MixTransport.cpp:165) against write in GasTransport::update_T (src/transport/GasTransport.cpp:40).
- Shared, one serial prewarm on the actual test object: race on m_visc_ok in MixTransport::update_C (MixTransport.cpp:179). This method refreshes mole fractions and invalidates flags even at fixed state.
- Shared with one mutex around each complete query, and independent native solutions: each control completed 200/200 numerical comparisons with no report.
- Probe and GasTransport.cpp / MixTransport.cpp compiled with GCC 15.2, -O1 -g -fsanitize=thread -fno-omit-frame-pointer, linked to existing partly uninstrumented Cantera build. OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=1. TSAN_OPTIONS=halt_on_error=1:exitcode=66. Races stop at first report, numerical effects undetermined. Controls do not establish general safety. Files on this machine: /tmp/cantera-ft-transport/{probe.cpp,run.sh,*-final.log}.
- Practical constraint: synchronize complete viscosity calls on this shared manager. Caller-visible immutability and a warm cache are insufficient. No Python runtime needed for this result.

## Experiment design

Use one instrumented native library for enthalpy_mass() and getNetProductionRates(), tested in separate processes. Same fixed-state cold/warm/locked/independent matrix. Each worker owns its output buffer for rates. Preserve the distinction between a positive race report and no observed race in a particular warmed query.

## Probe design and restoration recipe

"Cold" means first explicit property query after setting TPX on the measured instance. Mechanism parsing, factories, and any initialization done by constructors may already be warm. Independent solutions are constructed serially on the main thread. "Locked" covers the entire property call. Outputs are worker-local. Check all values against the reference on every iteration, including all species with a zero reference rate. One fresh process per mode, two workers released from one barrier. A first-report TSan exit is a race result even if no final numerical comparison count was printed.

For the native build, extract the tracked checkout into an empty directory (git archive HEAD), copy the populated ext and data/example_data submodules there, then use the checkout's SCons build with the GCC 15.2 Pixi environment. Full build and test files for this session: /tmp/cantera-ft-native.eC10wd/ (src-tree, build.sh, build.log, probe.cpp, run.sh, per-run logs). To reconstruct after /tmp is lost, set p to the GCC Pixi prefix, put its bin on PATH, set CONDA_PREFIX=$p and LD_LIBRARY_PATH=$p/lib, then run in the extracted tree:

```sh
scons -j6 build CC=x86_64-conda-linux-gnu-gcc CXX=x86_64-conda-linux-gnu-g++ \
  python_package=n f90_interface=n hdf_support=n system_sundials=n \
  system_blas_lapack=y blas_lapack_libs=lapack,blas googletest=none optimize=n \
  no_optimize_flags='-O0 -DNDEBUG' debug_flags='-g1' \
  cc_flags='-fsanitize=thread -fno-omit-frame-pointer' debug_linker_flags=-fsanitize=thread
```

Compile the following probe with the same g++, -std=c++20 -O1 -g -DNDEBUG -pthread -fsanitize=thread -fno-omit-frame-pointer, include the extracted tree's include and Pixi include, and link against the new build/lib with -lcantera_shared and -Wl,-rpath-link,$p/lib. Set LD_LIBRARY_PATH to new build/lib followed by Pixi lib, CANTERA_DATA to the extracted data directory, OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, and TSAN_OPTIONS=halt_on_error=1:exitcode=66. Run with two arguments: enthalpy or rates, then cold, warm, locked, or independent. Use a 60 s process timeout.

```cpp
#include "cantera/base/Solution.h"
#include "cantera/kinetics/Kinetics.h"
#include "cantera/thermo/ThermoPhase.h"
#include <algorithm>
#include <array>
#include <barrier>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <thread>
using namespace Cantera;

auto makeGas() {
    auto gas = newSolution("gri30.yaml", "gri30", "mixture-averaged");
    gas->thermo()->setState_TPX(1100, OneAtm, "CH4:1,O2:2,N2:7.52");
    return gas;
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    std::string query = argv[1], mode = argv[2];
    if (query != "enthalpy" && query != "rates") return 2;
    if (mode != "cold" && mode != "warm" && mode != "locked" && mode != "independent") return 2;
    auto evaluate = [&](const auto& gas, std::vector<double>& out) {
        if (query == "enthalpy") out[0] = gas->thermo()->enthalpy_mass();
        else gas->kinetics()->getNetProductionRates(out);
    };
    auto referenceGas = makeGas();
    std::vector<double> reference(query == "enthalpy" ? 1 : referenceGas->kinetics()->nTotalSpecies());
    evaluate(referenceGas, reference);
    auto a = makeGas(), b = mode == "independent" ? makeGas() : a;
    auto scratch = reference;
    if (mode == "warm") evaluate(a, scratch);
    std::array<int, 2> mismatches{};
    std::mutex mutex;
    std::barrier start(2);
    auto worker = [&](int index, auto gas) {
        std::vector<double> result(reference.size());
        start.arrive_and_wait();
        for (int n = 0; n < 100; ++n) {
            {
                std::unique_lock lock(mutex, std::defer_lock);
                if (mode == "locked") lock.lock();
                evaluate(gas, result);
            }
            bool ok = std::equal(result.begin(), result.end(), reference.begin(), [](double x, double y) {
                return std::isfinite(x) && std::abs(x-y) <= 1e-12 * std::abs(y);
            });
            if (!ok) ++mismatches[index];
        }
    };
    std::thread t(worker, 0, a), u(worker, 1, b);
    t.join();
    u.join();
    int failures = mismatches[0] + mismatches[1];
    std::cout << query << ' ' << mode << " mismatches=" << failures << "/200"
              << " size=" << reference.size() << " reference_max=" << std::setprecision(16)
              << *std::max_element(reference.begin(), reference.end()) << '\n';
    return failures != 0;
}
```

Build verification: clean SCons build succeeded. 175 build/src compile commands, 0 missing the TSan flag. readelf shows libcantera_shared depends on libtsan.so.2. ldd resolves the probe to the new shared library and the Pixi libtsan. External installed BLAS/OpenMP and system runtime dependencies were not rebuilt. No bindings loaded.

## Measurements: enthalpy

- cold: exit 66. SUMMARY: ThreadSanitizer: data race src/thermo/IdealGasPhase.cpp:299 in Cantera::IdealGasPhase::updateThermo() const
- warm: exit 0. enthalpy warm mismatches=0/200 size=1 reference_max=723528.4102222053
- locked: exit 0. enthalpy locked mismatches=0/200 size=1 reference_max=723528.4102222053
- independent: exit 0. enthalpy independent mismatches=0/200 size=1 reference_max=723528.4102222053

Enthalpy interpretation: IdealGasPhase::updateThermo() tests cached.state1 at src/thermo/IdealGasPhase.cpp:297 and writes that same double at :299 after updating the species reference arrays. TSan recorded both accesses on the shared phase. One serial warmup completed before thread launch avoids the observed cache miss for this fixed ideal-gas state. The result does not cover another temperature, phase type, cross-property access, a simultaneous state change, or two threads constructing phases.

## Measurements: rates

- cold: exit 66. SUMMARY: ThreadSanitizer: data race include/cantera/base/ValueCache.h:162 in Cantera::ValueCache::getScalar(int)
- warm: exit 0. rates warm mismatches=0/200 size=53 reference_max=1.18162122074202e-06
- locked: exit 0. rates locked mismatches=0/200 size=53 reference_max=1.18162122074202e-06
- independent: exit 0. rates independent mismatches=0/200 size=53 reference_max=1.18162122074202e-06

Rates interpretation: caller output was private, but BulkKinetics::updateROP() (src/kinetics/BulkKinetics.cpp:460) looks up a shared ValueCache entry. The cold report shows std::map lookup reading a key during allocation/insertion of the node by the other thread, both through m_scalarCache[id]. Warming the same manager before thread creation gave clean fixed-state runs for this mechanism. All 53 entries were compared for each completed call. One process per mode in these measurements. TSan stopped on the first race, so further conflicts inside a cold rate update remain unmeasured.

## Resume here

A shared Solution with fixed T/P/X already exhibits native races for all three first-query cases. In this test warming removes the observed reports for ideal-gas enthalpy and GRI-Mech net rates, while mixture viscosity continues to race. Mutex around the entire query or one independent graph per worker passed each tested control. Holding only a lock around ValueCache lookup would leave callers modifying the returned reference and other cached arrays outside that lock. Per-property locks also need to account for kinetics calling back into the same phase. Scope remains same-property calls on one state, one mechanism, one platform. Candidate next diagnostic: run different queries simultaneously on the same phase (enthalpy vs kinetics), including a serial state change after prewarm and before launching workers to force cache invalidation. No concurrent setters required. No library fixes or compatibility declarations made.

## Minimal native synchronization experiment

Question: what source change eliminates the observed races? In the disposable instrumented source tree only, added an explicit <mutex> include and a function-local static std::mutex with a std::lock_guard at the entry of each of GasTransport::viscosity(), Kinetics::getNetProductionRates(span<double>), and IdealGasPhase::updateThermo() const. This guard spans the cache refresh and all its associated writes. Under the fixed-state assumption, subsequent enthalpy consumers read the same completed arrays after updateThermo returns. No new object members, no layout changes. Each of the three distinct mutexes serializes its path across unrelated instances. Rate calculation can call updateThermo internally. Custom callbacks/reentrancy, competing methods using the same buffers, state mutation, and throughput have not been assessed. Do not infer a general-purpose locking policy from this experiment.

Incremental SCons rebuild succeeded. Re-linked the viscosity driver against this rebuilt library without the old probe's separately compiled transport overrides. Reused the thermodynamics/kinetics driver against the same updated shared library.

Patched results: viscosity (shared cold and warm), enthalpy (cold and warm), net production rates (cold and warm) all exited 0, no TSan report, 0/200 numerical mismatches each; 1,200 property calls total. No caller mutex. Logs mutex-{viscosity,enthalpy,rates}-*.log under the session directory. This is an existence proof for the three fixed-state workloads. For a proposed upstream change, prefer instance-scoped synchronization on the owners of mutable state, verify copy/clone semantics and lock ordering, and test cross-property calls and invalidation before broadening the contract.

## Removing shared scratch from a query

Source inspection: m_spwork in GasTransport::viscosity holds only the current matrix-vector product, used as denominators in the immediately following loop. multiply accepts a mutable output span, so a local vector<double>(m_nsp) or a worker-owned span suffices for this specific temporary. Remaining writes include the stored mixture viscosity, temperature-dependent transport coefficients, and mole fractions refreshed by MixTransport::update_C. Enthalpy species-reference arrays and kinetics rates of progress are state-dependent caches used by multiple methods; moving only disposable temporaries does not isolate those. A design for fixed-state parallel reads could compute and publish an immutable state-dependent cache and give each active call its own temporary buffer. Independent Solution::clone() per worker is an existing native alternative for duplicating the mutable managers. The earlier independent-mode tests used newSolution(), not clone().
Scratch-only test (/tmp/cantera-ft-scratch.I1xEsU): replaced m_spwork with a per-call denominators vector in the viscosity multiply and following sum. Ran without experimental source mutexes, with the original partial transport TSan build recipe. Shared cold exit 66 on m_temp (MixTransport.cpp:165), shared warm exit 66 on m_visc_ok (MixTransport.cpp:179), external-lock control exit 0 with 0/200 mismatches. Production source was unchanged. Allocation overhead was not measured.

## Different temperatures on one shared model

State semantics: two sequences setTemperature(T); viscosity() on one shared phase have no per-worker association between the setter and getter. Even individually synchronized calls can interleave. For a parallel temperature sweep, take model coefficients and composition from the initialized phase once, then evaluate viscosity at an explicit T with worker-owned intermediate values. For mixture-averaged ideal gases the species viscosity fits and molecular weights suffice for the Wilke mixture rule. Test an immutable model snapshot through current public C++ accessors, independently of legacy transport caches.

Completed explicit-T snapshot probe (/tmp/cantera-ft-sweep.VMG1aT/probe.cpp, run.sh, result.log). One shared const evaluator copied weights, five-term viscosity polynomials and fixed mole fractions once. Apply the same Tiny floor as MixTransport. For each species: polynomial p in log T, viscosity sqrt(T)*p*p. Use the Wilke mixing formula with a local species-viscosities vector and scalar denominators. No phase access or model writes in workers. Two threads start each iteration at a barrier and cycle through 500/800/1300/1800 K, offset by two slots so they always request different temperatures. Compared against ordinary serial setState_TP + viscosity on the original Solution, same gri30 mixture as before, 1 atm. All 200 calls within 1e-12 relative, exit 0, no TSan reports. Instrumentation covers the evaluator and driver, Cantera library used only during serial setup and reference generation. Only standard mixture-averaged gas transport tested; performance unmeasured. For integration factor out the existing species-fit and Wilke math for both APIs. A detached immutable evaluator retains the parameter/composition snapshot across later Solution changes; configuration updates would require a new snapshot. This is an API design experiment, no production source changes.

## API precedent

Drake explicitly supports sharing one System with a Context per worker; each Context owns state and caches (https://drake.mit.edu/doxygen_cxx/group__system__multithreading.html). FFTW permits parallel execution of a shared plan with distinct arrays via its new-array execution API (https://www.fftw.org/fftw3_doc/Thread-safety.html). For Cantera, name the API for its state semantics: current Solution state versus explicit temperature and captured composition. For many properties at the same worker-specific state, a reusable state/context may fit better than a separate evaluator for every property. Design comparison only; no new experiment.

## Drake-style redesign sizing (planning estimate)

Count handwritten diff churn (added plus deleted lines, including tests and bindings where specified). Physical file counts include comments/blank lines; no estimate is a measured patch. Cumulative milestones: 400–1,000 lines for native ideal-gas mixture viscosity at different T/X on a shared immutable model, per-worker state and reusable scratch, existing viscosity path reusing math; 2,000–5,000 total for a coherent native GRI-Mech slice adding enthalpy and net production rates with cache invalidation, compatibility path and native concurrency tests; 2,500–6,000 total including focused Python exposure/tests; roughly 15,000–40,000+ total for broad model/solver/binding migration. Last range is order-of-magnitude only. Assumes source-compatible legacy Solution as default-context facade, additive explicit contexts; no ABI-preservation mandate; includes no full audit of third-party dependencies, callbacks or Python GIL opt-out. Full range is especially sensitive to solver/extension coverage and preserving mutable mechanism edits. Static inventory at 8ede512e5: thermo 42,815 physical lines, kinetics 15,958, transport 7,960 in direct .h/.cpp files under include/cantera and src. Pressure point: Phase composition and state counter + mutable ideal-gas arrays; MultiRate holds shared reaction data and some rate evaluators update individual reaction objects; Flow1D holds direct phase and transport pointers. Per-context ownership must include nested caches, not just top-level state. First patch to calibrate estimates: two independently mutable T/X contexts, one model, viscosity parity under TSan, with legacy entry point sharing kernel.

## Coarser parallelism: reactor ownership and ReactorNet

Independent cases already have a documented C++ pattern (samples/cxx/openmp_ignition/openmp_ignition.cpp): serial construction, one cloned reactor and network/integrator per worker, then independent stepping. For one connected network, make a reactor a unit of work per trial RHS evaluation. ReactorNet builds one concatenated state and CVODE/IDA integrator; eval(t,y,ydot) calls updateState(y), then loops reactor-local LHS/RHS slices. Network initialization rejects duplicate top-level Solutions but surface kinetics deliberately uses adjacent bulk phases. updateConnected writes flow-device rates and wall times from both endpoints. Walls and inflows can read neighbor state; sensitivity application/reset and arbitrary callbacks also need ownership review. Candidate first experiment: ordinary bulk IdealGasReactors, each owning a Solution, coupled via a simple built-in wall, serial state and interface preparation, parallel local chemistry/derivatives, barrier before returning to integrator. Compare serial RHS at identical trial states, time histories, paired flux conservation, TSan, and total runtime vs serial. This is a source-based design assessment; no threaded connected-network implementation or benchmark run. Separate local adaptive time integration of connected reactors would require a coupling/time-integration algorithm with its own error/conservation analysis.

## SUNDIALS versus reactor-level threading

Both Cantera integrator wrappers explicitly allocate N_VNew_Serial (CVodesIntegrator.cpp:18, IdasIntegrator.cpp:17); bundled SCons source list selects nvector/serial (ext/SConscript:105). SUNDIALS OpenMP vectors are an optional backend for elementwise algebra/reductions. Selecting it would not parallelize Cantera's single RHS callback or distribute reactors. Dense solve can separately use SUNLinSol_LapackDense and threaded vendor BLAS depending on build/runtime. For one network, RHS and solver algebra normally occupy separate phases and can reuse the same cores. Independent solves running simultaneously, or threaded math called inside a parallel reactor loop, can create competing thread teams. Compare timings at fixed core budget: serial baseline, reactor RHS parallel with inner math single-threaded, and solver/BLAS parallel only; separately measure RHS and linear algebra plus total wall time and solver work. No speedup or active BLAS thread count measured. SUNDIALS 7.5 OpenMP vector docs: https://sundials.readthedocs.io/en/v7.5.0/nvectors/NVector_links.html#the-nvector-openmp-module

## Current release objective — fully GIL-disabled 3.14t and 3.15t wheels

Authoritative clarification: Python must remain GIL-off through normal import and use. Forced GIL-off must work. No speedup target. The earlier fallback/rejection proposal was a misunderstanding and is superseded. Native probes established real fixed-state races; the installed Python wheel has not yet been tested in these modes.

Safety-first design candidate: a Cantera-owned gate around complete Python-to-native operations can serialize unsafe calls while unrelated Python continues running. This is a candidate, not yet implemented or established feasible. Inventory every path into shared native state, including aliases, reactors/surfaces, global utilities and cleanup, object initialization/finalization, callback reentry and exception transfer, retained Python handles and exported buffers. Function-entry locking alone cannot protect an escaping view/pointer after release. Avoid deadlocks if callbacks enter Cantera or wait for another thread; define safe reentry/busy behavior and test it. Consider per-native-owner guards only where needed; separate Python wrappers can alias. Independent-object concurrency may be optimized later. Atomicity is per API call; a setter followed by a getter still needs application-level coordination for multi-call semantics.

First deliverable: installed 3.14t Linux wheel diagnostic job with GIL forced off, serial Python suite and subprocess concurrency regressions for same solution, alias, independent solutions, cross-property accesses, callbacks, lifetime and error paths. Assert runtime GIL state, enforce deadlock timeouts, compare against serial results where state is fixed, use TSan on instrumented bindings/native library and separate ASan/UBSan. Gate release on ordinary fresh interpreter (no override) staying off before/after normal import and workloads, plus explicit gil=0. Verify all generated module initializers and dependencies actually reached. Repeat for each shipped ABI/platform; checkout currently excludes 3.15 via SConstruct metadata. Sources: https://docs.python.org/3.15/howto/free-threading-extensions.html and https://docs.cython.org/en/latest/src/userguide/freethreading.html

## Local SCons build and Python 3.14t viscosity regression

Installed conda-forge CPython 3.14.10 free-threading build in /tmp/cantera-python314t/.pixi/envs/default. Interpreter reports cpython-314t-x86_64-linux-gnu, Py_GIL_DISABLED=1 and GIL disabled at startup; Cantera absent from that environment. Used separate clean git-archive source tree of 8ede512e5 with populated submodules; scripts, manifest, lockfile and logs under /tmp/cantera-python314t. SCons runs from prior native toolchain with explicit python_cmd targeting the t interpreter. Use PYTHONPATH=src-tree/build/python, no Cantera installation. Regression script test_shared_viscosity.py asserts loaded paths and ABI suffix, compares two workers with separate serial reference, coordinates each of 100 reads per worker on each of 5 fresh test objects. Modes include shared/aliased cold/warm, locked, independent and unforced import.

Clean SCons build succeeded. Normal unforced import verified that the package, _cantera and transport modules come from src-tree/build/python; both extensions have the 314t suffix. RuntimeWarning specifically names cantera._cantera as enabling the GIL. GIL switched from off before import to on after import. This fails the target default-import contract in the unmodified checkout. SCons builds a wheel as an intermediate; none was installed.

Restart requested. Independent clean source/build directory /tmp/cantera-314t-rerun.GT0whK, same 8ede512e5 baseline and isolated 3.14t interpreter. Rechecked ABI and absence of installed Cantera before starting. Previous run logs had completed with 66/1000 shared cold and 30/1000 shared warm mismatches, 163/1000 alias cold and 162/1000 alias warm, zero for both controls. New test retains first bad value to quantify effect; mismatch counts are schedule-dependent. Partial TSan instrumentation does not cover interpreter locks, so a Python-Lock TSan report alone cannot establish a race in the externally serialized mode.

Fresh run completed at /tmp/cantera-314t-rerun.GT0whK. SCons build exit 0. PYTHONPATH loaded both _cantera and transport from src-tree/build/python/cantera with cpython-314t suffix. Ordinary import turned GIL on at _cantera. With -X gil=0, GIL stayed off. Reference viscosity = 4.42890126456976e-05 Pa s. Failures per 1000 queries: shared cold 157 (first inf), shared prewarmed 98 (first 3.5788073297717495e-05), alias cold 112 (first inf), alias prewarmed 21 (first inf), Python lock 0, independent objects 0. Cold means first read on each of 5 fresh objects then continued reads; counts cover all reads. Partial TSan diagnostic repeated via Python, instrumenting GasTransport.cpp and MixTransport.cpp with original SCons library: shared and alias reported MixTransport.cpp:165, shared prewarmed :179, independent exit 0. Wrong numerical results independently observable without TSan. No claim of detected memory corruption. Replay: bash /tmp/cantera-314t-rerun.GT0whK/run.sh shared (use shared-warm, alias, alias-warm, locked, independent, import for the other cases); expected exit 1 on mismatches. Source fixes and library-wide validation remain outstanding.

## Viscosity fix options and selected patch

For the measured same-manager/fixed-state bug, a Cython module lock around the getter would cover Python aliases at the cost of serializing independent Python callers. Per-wrapper locks miss aliases; per-native-owner Python locks need shared lifetime/alias bookkeeping and do not help other language clients. GasTransport already owns the cache/scratch, Transport is noncopyable, and Transport::clone constructs a new manager. Added a private std::mutex per GasTransport and std::lock_guard across the full inherited viscosity() calculation. Independent managers do not share the lock. Native signatures unchanged; C++ class layout changes, so rebuild dependents deriving from / allocating these classes. This covers competing calls using this implementation, not concurrent setters, competing cache users (e.g. thermal conductivity), or separate viscosity overrides. No free-threading declaration. Alternative immutable model + per-context scratch/caches remains relevant for broader coverage. Native regression uses a separate transport manager for reference and exercises first and repeated concurrent calls.

Rebuilt patched C++ library and 3.14t bindings with SCons and imported via PYTHONPATH. Forced-off Python probe: 0/1000 wrong in each of six modes (shared cold/warm, aliases cold/warm, independent and externally locked). Prior unpatched equivalent shared/alias cases were 157/98/112/21 wrong. Targeted TSan repeated with the patched transport translation units instrumented and same Python caller: cold/warm shared, cold/warm aliases and independent, all exit 0 with zero mismatches; no TSan report in those paths. Logs /tmp/cantera-python314t/mutex-results/. These checks exercise the native fix through Python without any binding lock.

Regression suites: SCons test-transport with bundled googletest passed all 29 tests, including GasTransportTest.concurrentMixtureViscosity. Existing test/python/test_transport.py loaded the SCons build with PYTHONPATH under 3.14t -X gil=0 and passed 92 tests (4 pytest fixture deprecation warnings). Julia/MATLAB entry points were inspected, not executed. No throughput benchmark. A per-object mutex is an ABI layout change; a process-wide function-local lock would avoid it but serialize all independent managers. Further investigation should consider other methods sharing the same mutable transport state before making a broader free-threading declaration.

## Library-wide policy exploration

Scope broadened beyond the viscosity fix. Source review: Solution returns independent handles to thermo/kinetics/transport, Phase exposes inline temperature and a borrowed composition span, Cython calls C++ directly, and Julia/MATLAB use generated C APIs. Locking Solution alone misses these paths. A shared coarse C++ guard at language-operation boundaries would amortize over nested native work, but requires all participating entry points, alias/lifetime handling, safe callback and teardown semantics. Direct native callers need an explicit access contract or a redesigned API. Global caches/factories/configuration also need an independent audit for use across disjoint object graphs. No additional production fixes in this step. Measuring uncontended guard cost on a clean optimized pre-mutex baseline at /tmp/cantera-ft-guard-cost.jQyGcd.

Optimized native baseline compiled with SCons -O2 -DNDEBUG, GCC 15.2, bundled SUNDIALS, BLAS enabled. Diagnostic benchmarks the same unpatched library in all cases; std::mutex in an external C++ entry helper models an uncontended region. Pin one CPU, BLAS/OpenMP one thread, 12 randomized-order blocks, first two discarded, direct vs one lock per call vs per 100 calls, inline temperature with compiler barrier, warm viscosity, and a fresh constant-pressure ideal-gas ignition network advanced 100 times. Excludes object construction and solver initialization from timing. This measures representative placements, not binding/frame overhead, reentrancy checks, dispatcher overhead, contention or an entire application.

Measured median ns/call (last 10 randomized blocks; direct / guarded each / guarded per 100): temperature 1.831 / 12.103 / 1.830, mixture viscosity 269.450 / 281.087 / 269.432, network advance 69,256 / 69,212 / 69,153. Reactor differences within observed noise; native microbenchmark for one machine, not a general performance guarantee. On the unpatched SCons 3.14t build, mixed.py also ran 2 threads sharing one native gas via Python aliases: one external lock spanning set TP + viscosity + enthalpy + rates; all 1,000 compound operations at two T/P states matched independent serial references, GIL stayed off. This illustrates a region covering several caches, not a test of library-wide coverage. Recommendation: avoid replicating per-method locks across the hierarchy. Candidate near-term safety policy for managed callers is a single native admission guard acquired once per outermost operation, shared by Cython and C API and exposed as a scoped region for direct C++ and multi-call transactions. Audit raw handles/views, callbacks/reentry, native-created workers and lifecycle separately; avoid claiming universal safety for callers bypassing the region. Dedicated contexts/ownership allow concurrency later. Previous viscosity patch remains the only production change.

## Python boundary guard prototype

Removed the previous native viscosity mutex, API comment and native concurrency regression. Prototype uses one interpreter-local threading.RLock in cantera._guard, imported by participating Cython modules. Scoped across the full Python property access or solver operation; covers same-wrapper, alias and separate managers. Prototyped viscosity, thermal_conductivity, enthalpy_mass, net_production_rates, TP and TPX getters/setters, and ReactorNet.advance/step. No package-level GIL declaration. Direct C++ and external C callers bypass this Python lock; generated C API wrappers could participate in a future common native scheme. Cross-thread callback waits and uncovered native access remain design limitations.

Validated the Python RLock prototype under 3.14t -X gil=0 via PYTHONPATH, using rebuilt Cython extensions against the original unpatched core. Same-object and alias viscosity cold/warm each 0/1000 wrong; independent 0/1000. Three-thread mixed test (one TP writer, two readers on aliases) checked 4,000 individual property values against either of two complete serial states, all passed. ReactorNet.advance entered a wall callback 98 times that called guarded enthalpy on the calling thread. A setter exception released the lock for another thread. Bounded callback-to-worker test confirmed that a second thread attempting viscosity during advance could finish only after advance released the lock; an unbounded callback join would deadlock. Test suite: 93 Python transport tests passed, including new GIL-off alias regression. Timings (baseline/guard in ns, medians of 9 x 10,000, pinned CPU, native -O0 builds, no claim about release performance): T 24/24, TP 76/197, enthalpy_mass 222/354, net_production_rates 10397/10527. Control tree had prior viscosity-only native mutex which none of these timed operations uses. Results/scripts in /tmp/cantera-314t-rerun.GT0whK/guard-results. No TSan claim for Python lock. No automatic coverage for other properties/methods or lifetime operations; ordinary default import still eligible for GIL fallback.

## Compiled coarse-guard comparison

Previous prototype used a Python threading.RLock through Python context-manager calls from Cython. Replacement experiment: one C++ PythonOperationGuard exported from the _utils extension module's C API. Native bookkeeping tracks owner, recursion depth and solver entry. Competing ordinary property calls wait with the Python thread state detached. Guarded reads may re-enter on the owner thread; a nested guarded write or solver entry raises RuntimeError. Solver mode (advance/step) rejects competing guarded calls on other threads rather than holding a callback's worker in a wait. Conservative: any competing protected object, for the whole solver call, even when no callback is in flight. Coverage restricted to the previous experimental entry points. Not a package-wide guarantee for arbitrary Python user code or finalizers reached by unguarded or ordinary operations.

Compiled solver guard results: clean completion of SCons build; used PYTHONPATH and CPython 3.14.10t -X gil=0. Tested 4,000 same-object/alias viscosity queries (cold/warm), 1,000 independent controls, and 4,000 mixed-property queries racing against TP writes on two aliases: zero numerical mismatches. Reactor + transport suites: 518 passed, 30 skipped. Focused tests for advance and step include same-thread reads of the active reactor phase (enthalpy, since the reactor clone uses transport model none), rejection of recursive solve/write, fail-fast worker read inside a callback, and successful worker entry after the solver returns. Verified with GIL both off and on. Callback error propagation and release also checked separately. This conservative fail-fast behavior applies even to unrelated objects while another guarded solver is active. Callback deadlocks outside guarded solver calls, including user-supplied code during conversion/rate evaluation, remain unaudited.

Fresh timing comparison in /tmp/cantera-314t-rerun.GT0whK/compiled-results/{no-guard,rlock,cpp}.times. Rebuilt RLock comparison separately. Median of three process medians with each using 9 x 10000 reads, pinned CPU, 1 BLAS thread, all at native -O0. Times (ns, no guard / Python RLock / C++ guard): T control 24/24/24, TP 76/199/110, enthalpy_mass 216/351/262, net rates 10379/10600/10462. Useful for comparing prototype paths; release and platform costs unmeasured. The native library in the RLock/baseline tree still contains the old viscosity-only mutex; none of the timed operations use viscosity.

Dedicated Pixi environment: `pixi run -e free-threading scons build` builds the bindings; `pixi run -e free-threading python -X gil=0 -m pytest test/python/test_transport.py` exercises them. The environment inherits the core build toolchain and PYTHONPATH. Verified installation on linux-64, CPython 3.14.8 with the 314t SOABI, GIL off at startup and PYTHONPATH pointing to build/python. Use a clean build tree when switching ABIs.

## Worker waits during guarded kinetics reads and TP writes

Ran `compiled-results/run compiled-results/non_solver.py` in `/tmp/cantera-314t-rerun.GT0whK` against the SCons build on CPython 3.14.10t. Asserted GIL disabled after import. A Python CustomRate invoked by net_production_rates submitted a worker reading enthalpy_mass on an independent Solution. The worker signaled immediately before the read. Its future timed out after 0.3 s inside the callback and returned within 2 s after the rates getter completed. Repeated with a tuple subclass whose __getitem__ submitted the same work during a TP write. Same outcome. These are bounded demonstrations of the wait cycle an unconditional future.result() would create. No numerical failure measured in this experiment.

Next implementation slice: move user-controlled TP unpacking and numeric conversions before guard entry, while resolving None defaults from current state and committing the update under one guard. For explicit Python rate callbacks entered from a guarded operation, retain exclusive native-state ownership and mark callback depth for its duration. On callback entry wake existing waiters as well as rejecting new competing guarded calls. Restore depth on nested return and exception. Keep the existing whole-solver rule until other callback paths are covered. Test both arrival orders, propagation and cleanup, plain concurrent reads, and the two reproductions above. Audit same-thread read reentry separately, especially recursive kinetics evaluation. Wider guard coverage and the extension GIL opt-out are subsequent milestones.

## Func1 callback depth and TP input conversion prototype

Implemented callback depth on the shared C++ PythonOperationGuard. The Cython Func1 trampoline marks entry only when the current thread owns a guarded operation, and leaves in finally after converting the callback result or saving the exception. The outermost callback wakes all waiters. A competing guarded call checks the marker on both the fast and waiting paths and raises RuntimeError during the callback. Nested callbacks retain the outer marker. Solver admission still covers the whole solver call. ExtensibleRate delegates use a separate trampoline. Implicit calls to Python during TPX handling and same-thread recursive evaluation of active kinetics caches still need review.

TP indexes each supplied element once and converts non-None inputs to C doubles before guard acquisition. None reads the native phase temperature/pressure inside the same guard as setState_TP. A worker invoked by __getitem__ can update pressure before the setter commits, and a worker invoked by __float__ can read the phase. For a Solution subclass overriding T or P, None now retains the underlying native value.

Rebuilt the isolated 3.14.10t SCons tree with build.sh. Used compiled-results/run and pytest -o pythonpath= to import the extension under src-tree/build/python while running repository tests. The repository pytest configuration otherwise prepends the regular-ABI workspace build. Five focused cases passed with GIL disabled and enabled, including callback success, nested exception, outer exception, subsequent worker access, TP input conversion, and both reactor solver entry points. Compiled the new native guard test with the bundled GoogleTest sources and ran it ten times. The preexisting waiter stayed blocked during ordinary ownership and completed exceptionally during the callback. The prior GIL-off mixed TP writer / alias reader stress test matched the serial reference on all 4,000 property reads. No change to extension import policy. Release timings and 3.15t validation remain open.

The GIL-disabled Python thermo, reaction, reactor, transport, and Func1 suites reported 1,329 passed, 68 skipped, and one expected failure. This run preceded adding the callback-success parameter, which passed in the focused rerun. SCons exited successfully. Doxygen reported missing BibTeX during documentation generation.

## ExtensibleRate baseline at 29f4224a6

In compiled-results/extensible_before.py, both ExtensibleRateData.update and ExtensibleRate.eval waited 0.3 s for independent guarded worker reads. Workers completed after the outer net_production_rates returned. At 1000 K and one atmosphere, an irreversible H + OH => H2O rate with k = T gave H2O production 0.03712828279998848 kmol/m³/s. A same-thread, same-state alias read inside eval saw zero. A separate one-shot eval exception followed by a same-state retry also returned zero. The data callback had already cached T, so its next update returned false and the native handler skipped the unfinished coefficient calculation. Both diagnostics used the SCons extension on 3.14.10t with the GIL disabled.

## ExtensibleRate callback and native kinetics reentry prototype

Both update and eval dispatch through callback_d_vp. Mark callback depth there across the Python call, return conversion, and exception capture. This marks callbacks only when the current thread owns the coarse Python guard. Standalone calls through unguarded Python getters can still overlap on different threads.

A private C++ RateUpdateGuard at entry to BulkKinetics::updateROP and InterfaceKinetics::updateROP tracks native Kinetics addresses on the current thread. Stack frames live on the caller's stack, with one thread-local head, no allocation, mutex, or per-object lock. A recursive entry fails before touching the target's rate caches. Aliases, indirect cycles, and native solver callers go through the same check. Different mechanisms may evaluate one another on the owning thread. Concurrent native calls from other threads still require external synchronization. Other paths, including numerical derivative callbacks after updateROP returns, are outside this check.

MultiRate records an unfinished group of coefficients across its update and getRateConstants stages. A failed update, per-rate state refresh, or coefficient evaluation forces the next successful update to evaluate the group again even if the data delegate already cached the temperature. Clear the flag after writing every coefficient. Users' own callback side effects are outside Cantera's recovery logic.

Rebuilt with SCons, CPython 3.14.10t, using PYTHONPATH. The two stage-specific tests and the surface/bulk cycle passed with the GIL off and on. Covered independent same-thread kinetics reads, cross-thread rejection, same-native-object alias recursion, and a numerically checked retry on a worker after an uncaught callback exception. The mixed TP writer and alias reader check again returned 4,000 valid property values. Diagnostic logs are in /tmp/cantera-314t-rerun.GT0whK/compiled-results.

Six GIL-disabled pytest suites (kinetics, reaction, reactor, thermo, transport and Func1) reported 1,447 passed, 69 skipped and one expected failure. The surface/bulk cycle test was added after collection and passed separately. Native single-thread GRI30 getNetProductionRates microbenchmark: median across five alternating process runs per build, 12,000 calls each, pinned CPU and one BLAS thread. Cached state 9.746 µs before / 9.745 µs after. Alternating 1000/1001 K including setState_TP 65.514 µs before / 65.904 µs after. Both shared libraries at -O0. Control is the earlier 3.14t tree with matching kinetics sources from before this patch and the viscosity-only change, which this transport-free benchmark does not exercise. Source and measurements: compiled-results/extensible_cost.cpp and extensible-cost.log. Release-build cost remains unmeasured.

Next high-value check is cross-thread entry via common kinetics array helpers, e.g. forward_rate_constants racing net_production_rates on a shared mechanism. The former bypasses Python guard admission. Inventory direct and helper-based array getters, check nested calls and implicit conversions, then extend admission and run alias regressions. Keep the extension GIL opt-out pending broader coverage.

## Design review after the ExtensibleRate prototype

Recommendation: pause per-endpoint rollout. A single compiled gate across Python access to shared Cantera state fits a safety-first wheel with aliases and no requirement for parallel native execution. Handwritten enter/try/finally/leave plus per-developer read/write/solver choices is too easy to bypass. AST inventory in thermo.py, kinetics.py, transport.py and reactor.py counts 535 non-underscore method definitions directly in classes, including 437 property getter/setter definitions. This is a measure of binding surface, not a count of required guards. Only ten binding bodies in those files call enter_operation directly today.

Prefer a normal, guarded binding path for each family with build-checked coverage and explicit exceptions. A new rate-array property should select a native method through a guarded shared accessor. A direct native call outside approved implementations should trigger a reviewable build/CI failure. Prototype this with kinetics rather than assuming a decorator or Cython transform can intercept all paths. Test detection by deliberately adding an ordinary unguarded property. Cover paths in both SCons and wheel builds. A source checker proves a convention and needs an inventory of additional entry points such as slots, constructors, native references/views and disposal. Stronger enforcement would isolate raw native handles if the checker becomes too permissive.

Scope admission around one meaningful native operation. For SolutionArray state getters, selecting a location and reading its phase must be coordinated as a unit. Guarding only the scalar accessor leaves an interleaving between those steps. Prepare caller-controlled arguments outside admission and decide which state-dependent parts must remain inside. Centralize transitions from native code to user callbacks; fail-fast contention in an active callback is a visible contract. Review the current rejection of unrelated work during a whole solver call. A default assumption that every getter can safely reenter is too broad. Native recursion/cached-coefficient retry fixes address numerical correctness reproducible on one thread and should be independently reviewable. Acceptance includes actual shared alias, compound-operation, callback, and release-build performance tests. No new synchronization implementation in this design-review step.

## Coarse guard across kinetics array queries

Resume runtime concurrency testing per user direction. Prior SCons build (including the ExtensibleRate and recursive-update fixes) failed all five new focused cases under 3.14.10t with GIL off. With two readers and a TP writer on a shared h2o2 Solution and selected-species alias, at least one returned array matched neither full serial state. In all four combinations of outer getter (net_production_rates or forward_rate_constants) and delegate stage (update or eval), the worker entered forward_rate_constants during the callback. Baseline log in compiled-results/rate-arrays-before.log.

Moved admission into the common compiled Cython helper for all 37 one-dimensional kinetics array getters. The existing shared guard spans the native dimension lookup, allocation of a private NumPy double array through the C API, and filling its span. Empty arrays skip the native call. Species selection reads from the completed array outside admission. Dimensions come from C++ directly so subclass dimension-property overrides cannot execute during admission. This experiment assumes a fixed mechanism and a fixed species selection. Structural edits, matrix getters and derivative callback reentry are outside this verification.

SCons build and all five focused cases passed forced GIL-off; four callback cases passed GIL-on. Post-change ThreadSanitizer instrumented BulkKinetics.cpp and IdealGasPhase.cpp by preloading those two translation units against the same rebuilt native library. Positive control with the older Python bindings under /tmp/cantera-python314t/src-tree/build/python reported a shared ValueCache map read/write in BulkKinetics::updateROP, exit 66. Current bindings, same two readers plus TP writer: 2,000 complete arrays matched at rtol 1e-12 and no TSan report. CPython and the remaining native code were not instrumented.

Broader stress: three GIL-disabled threads, TP writer alternating between two states, two readers rotating through all 37 getters (one on a species slice). Of 2,220 arrays, strict 1e-12 relative comparison also failed on 163 arrays in the single-thread control. Deviations were in temperature derivatives that use numerical differentiation. With 1e-5 relative tolerance for _ddT and 1e-12 elsewhere, zero mismatches in both serial and threaded runs, absolute tolerance zero, matching NaNs allowed for undefined entries. Individual reference arrays are from a separate serial Solution at each state. Diagnostics and logs under compiled-results/rate-arrays-*.

Six GIL-disabled suites (kinetics, reaction, thermo, reactor, transport, Func1) reported 1,451 passed, 69 skipped and one expected failure. After the final helper rename the SCons rebuild and five focused cases passed again. The 37-getter, 2,220-array run also passed under the same targeted TSan instrumentation with no report.

## Matrix getters on a fixed mechanism

Checkpoint d3e0cb345 pushed. Baseline on its SCons-built 3.14.10t extension, -X gil=0: 15 matrix properties x two aliases x 30 samples = 900 matrices in the serial control matched one of two reference states at rtol 1e-12 and atol 0. Two simultaneous readers and a TP writer raised “Cannot apply another perturbation as state is already perturbed.” Targeted TSan (same instrumented native translation units as the 1D probe) reported a data race in BulkKinetics::updateROP via netRatesOfProgress_ddX. Artifacts compiled-results/matrix-baseline{,-serial,-tsan}.log. Installed SciPy 1.18.1 in the temporary interpreter to check actual CSC output. Preexisting empty-mechanism probe on air-no-reactions.yaml: dense stoichiometry, forward ROP ddX and net production ddX shapes (8,0), (0,0), (8,0); sparse mode raises IndexError on empty buffers in the existing converter.

Routed all 15 matrix getters through the same PythonOperationGuard Read admission as the 1D array getters. The helper evaluates the native accessor into an owned Eigen sparse matrix while holding the guard, then releases it before dense or SciPy CSC conversion. Dimensions come from that snapshot. Native callable adapters in kinetics_utils.h follow the existing 1D wrapper pattern. No change to the C++ kinetics implementation in this step.

Rebuilt through SCons and imported using PYTHONPATH. After the fix, 900 matrices from two concurrent readers matched a complete serial state in dense output and another 900 in CSC output. The reference and stress runs used the same fixed h2o2.yaml mechanism, fixed composition, alternating TP writer, selected-species alias, rtol 1e-12, atol 0. Targeted TSan repeats also exited 0 with 900/900 matches per format and no report in the instrumented BulkKinetics.cpp and IdealGasPhase.cpp paths. Matrix stress script and logs in compiled-results/matrix-*. Initial post-change diagnostic accidentally enumerated the new module-level helper as a public getter; restricted discovery to @property and verified exactly 15 getters in both baseline and guarded runs.

Repository tests cover concurrent matrix reads and state updates, entry through a matrix getter during ExtensibleRate.update/eval, and a contending worker calling a matrix getter during a guarded callback. A separate sparse conversion test permits a worker to change TP before the SciPy constructor returns and verifies that the returned matrix still matches the earlier state. Focused GIL-off tests passed; callback and sparse-conversion tests also passed with GIL enabled. Empty-mechanism results reproduced the preexisting behavior in both modes. Scope remains fixed-mechanism access. Concurrent structural edits, global sparse-mode changes, and correctness of reentry during an in-progress numerical perturbation are separate verification questions.

Seven GIL-disabled suites (kinetics, reaction, thermo, reactor, transport, Func1 and Jacobian) reported 1,760 passed, 68 skipped and five expected failures. This run preceded the new sparse snapshot test and the final move of the owned Eigen matrix into the existing converter. Rebuilt with SCons after that change; nine focused cases passed and both dense/CSC TSan runs again matched all 900 matrices each. The matrix work is local to the working tree following the pushed checkpoint.
