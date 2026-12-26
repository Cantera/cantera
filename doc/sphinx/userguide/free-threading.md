# Using Cantera with free-threaded Python

Cantera 3.2 ships [wheels for free-threaded CPython 3.14][wheels] on Linux and
macOS. You can install and import Cantera on these interpreters.
**Concurrent calls into Cantera are still experimental**, even when each thread
has its own objects. For reliable parallel calculations today, use separate
processes and construct the Cantera objects in each process.

[wheels]: https://pypi.org/project/cantera/3.2.0/#files

Give each thread its own `Solution` and dependent objects. Sharing a single
`Solution` across threads is unsupported, even if every thread only reads
properties. A property lookup can update cached values that another thread uses.

## Check the interpreter after imports

A free-threaded build of CPython can run with the global interpreter lock (GIL)
enabled. CPython can enable the GIL when it imports an extension that hasn't
declared support for free threading. This can happen during `import cantera`
itself. Check **after** importing Cantera and the other libraries your calculation
uses. Check again if you load extensions later.

```python
import sys
import cantera as ct

print("GIL enabled:", sys._is_gil_enabled())  # CPython 3.13 and later
```

`False` means the GIL is currently disabled. This check tells you nothing about
how Cantera or its dependencies protect shared data. Forcing the GIL off can
expose races in any of them. See the
[CPython free-threading guide](https://docs.python.org/3/howto/free-threading-python.html)
for details.

Importing `cantera.ck2yaml`, `cantera.cti2yaml`, `cantera.ctml2yaml`, or
`cantera.lxcat2yaml` imports `ruamel.yaml` even if you never run a conversion.
If it loads a version of `_ruamel_yaml` without declared free-threading support
(such as `ruamel.yaml.clib` 0.2.15), CPython can re-enable the GIL for the
entire interpreter. Run the converter in a separate process to avoid affecting
later calculations.

## Give each worker its own objects

Threads can use objects prepared in the same process without transferring data
between processes. Here, the main thread loads the mechanism and prepares a
separate `Solution` and `SolutionArray` for each task before starting the pool.

`max_workers=2` allows up to two worker threads. With the GIL enabled, the
two `equilibrate()` calls run one at a time because Cantera holds the GIL
during each solve. Disabling the GIL allows the solves to overlap, but for
such small calculations the overhead of starting threads can outweigh any gain.

```python
from concurrent.futures import ThreadPoolExecutor
import cantera as ct

def make_case(temperature):
    gas = ct.Solution("h2o2.yaml")
    gas.TPX = temperature, ct.one_atm, "H2:2, O2:1, N2:3.76"
    return gas, ct.SolutionArray(gas)

def calculate(case):
    gas, states = case
    states.append(gas.state)
    gas.equilibrate("HP")
    states.append(gas.state)
    return tuple(states.T)

cases = [make_case(t) for t in (300, 500)]
with ThreadPoolExecutor(max_workers=2) as pool:
    print(list(pool.map(calculate, cases)))
```

Keep reactors, reactor networks, adjacent phases and callbacks with the worker
that owns their state. A slice such as `gas["H2"]` still refers to the original
phase. Making a new list of existing `Species` or `Reaction` objects also leaves
the underlying inputs shared. Building a phase can modify those inputs, so load
fresh ones for each case.

## Limits that apply even to independent objects

- Load extensions and register custom models serially before starting workers.
  Cantera 4.0 protects the registry of built-in factories during initialization.
  Adding models to a factory or updating Python class mappings still requires
  coordination.
- Set data directories, warning behavior and rate constant options before starting
  workers. Leave them fixed until all workers finish. Avoid deprecated calls since
  emitting a warning can itself change shared state.
- Load mechanisms serially and avoid changing or evicting input files while
  workers are using them. Independent loads can share cached YAML metadata
  that Cantera updates while formatting input errors.
- Serialize all HDF5 access, including opening and closing files, even for
  separate files. HDF5 builds vary in thread support. Include calls through
  other libraries such as h5py in the same coordination, or do all file I/O
  after the workers finish.
