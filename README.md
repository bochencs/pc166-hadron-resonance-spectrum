# PC-000166 · Higher D200 pole on sheet (−,+)

The accepted rectangle is **[7141117, 7146261] + i[−58900, −54300]** in
millionths of the pion mass. The official objective is **5144**, down from
126000. There are two distinct sharp widths:

- **3559 geometrically.** An interval contraction and implicit derivatives
  locate the real extrema of the pole over the full coefficient box.
- **5144 for this checker.** A finite list of interval probes rules out every
  narrower rectangle under its half-plane test and depth limit.

These statements concern coefficient rounding in the specified two-channel
fit at the fixed D200 masses. They do not reduce statistical or fit-model
uncertainties, or extrapolate the resonance to physical quark masses.

## Reproduce

Run here with Python 3 and `mpmath==1.3.0` in normal mode. For another
checkout adjust `PY` and `CHECK`. The official directory must also contain
its original `records.json` and `d200.json`.

```sh
PY=../../.venv/bin/python
CHECK=../../hf_pc_tasks/tasks/PC-000166/tests/verifier/check.py
"$PY" -B -I generate_certificate.py
"$PY" -B -I "$CHECK" submission | cmp - check_output.txt
"$PY" -B -I verify_tightness.py
"$PY" -B -I verify_checker_limit.py "$CHECK"
```

`cmp` is silent for a byte match. Only `submission/pole_box.json` is checker
input. `verify_tightness.py` uses the exact mass fractions directly, with
neither the official code nor any data download. `verify_checker_limit.py`
checks the official script digest, loads it read-only and tests that specific
implementation. See `Proof.md` for both proofs and `log.md` for the run record.
