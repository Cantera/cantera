# Writing Tests

## Concurrency tests

Add a regression test when fixing a race or deadlock. Also add one when a change
introduces shared state that independent callers can reach, such as a cache or
a lazily initialized registry. Identify which operations need to overlap and
what must still be true when they finish.

- Give each worker its own Cantera objects. Keep unrelated setup serial so the
  test exercises only the shared state of interest.
- For first-use bugs, run in a fresh process. Even computing a serial reference
  can initialize the state under test, so compute it afterward.
- Use `runConcurrent` from `test/concurrency/concurrency.h` to start C++ workers
  together without sleeps. It joins the workers and reports their exceptions.
  Call `appdelete()` only after all workers have finished.
- Compare results with a serial run or check an observable property of the
  final state. Run C++ regressions under ThreadSanitizer when possible, since
  a data race can leave the results unchanged.
- For free-threaded Python tests, check that `sys._is_gil_enabled()` returns
  `False` after importing all dependencies.

Run the C++ suite with `scons test-concurrency`. If a test needs a fresh
process, give it a separate executable and set a timeout in `test/SConscript`
so a deadlock fails the test.

## Python Tests

- To allow use of deprecated methods in Python tests, use the decorator:
  ```python
  @pytest.mark.usefixtures("allow_deprecated")
  ```

### Transition from `unittest` to `pytest`

Starting in Cantera 2.6, we transitioned from using the built-in `unittest` module to
run Cantera's Python test suite to using the `pytest` framework. However, many of the
existing tests are still written in the `unittest` style (which is also supported by
`pytest`). The following recommendations apply to new tests and tests that are being
significantly modified:

- Use `pytest`-style asserts instead of `unittest` member functions like
  `assertWhatever`. Examples:
  ```python
  assert 0 <= idom < len(self.domains)
  assert gas.n_species == N + 1
  assert "X_H2" in header.split(",")
  ```

- Use `pytest.approx` in preference to `assertAlmostEqual`. Add
  `from pytest import approx` to any test file that doesn't already contain it.
  Examples:
  ```python
  assert q1.T == approx(T1)  # scalar
  assert sl_mole == approx(sl_mass, rel=0.1)  # specific relative tolerance
  assert list(jet.X[k, :]) == approx(list(self.sim.X[k, :]), tol_X)  # arrays
  assert X == approx([0.07748481, 0.048165072, 0.01446654])
  ```

- Use `with pytest.raises` instead of `unittest`'s method of handling "assert raises".
  Example:
  ```python
  with pytest.raises(ct.CanteraError, match="No component named 'spam'"):
      self.r1.set_advance_limit("spam", 0.1)
  ```
