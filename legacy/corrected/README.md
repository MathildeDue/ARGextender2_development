# Stopping-corrected Perl comparator

`targetAsm_stopfix.pl` is **not** the baseline. It is a separately named comparator: the vendored human-microbiome `targetAsm.pl` (`../human_microbiome/targetAsm.pl`, SHA-256 `585a3b19…`, unchanged) with **one line changed** to correct the stopping bug found in the M2 pilot (2026-10-23). The vendored baseline and the original ARGprofiler pipeline are not modified. The exact change is `../patches/stop_rule_fix.patch`; applying it to the vendored script reproduces this file byte for byte (`tests/test_legacy_stopfix.py`).

| File | SHA-256 |
|---|---|
| `targetAsm_stopfix.pl` | `7607916deb4a98c8fa443d6f280aaf594fe62da1723a9fe044a2387fab9185cd` |
| `../patches/stop_rule_fix.patch` | `a9dd8eabc1036d21b17c215743d5b01647561e47b294d7eafc23deeb54c4afcd` |

Licence: Apache-2.0, as the vendored script (`../LICENSE`).

## The change

```diff
 		# update iter
-		if(0 < $iter) {
+		if(0 < $iter && 0 < $reAsm) {
 			--$reAsm;
 		}
```

## Why the original does not stop

The main loop runs `while($reAsm)`. With a positive `iter` (the pipeline uses 25), `$reAsm` starts at `iter` and is meant to count down the remaining iterations. When the summed `readCountAln` does not increase, the "no improvement" branch sets `$reAsm = 0`; but the next statement decrements it unconditionally (`if(0 < $iter) { --$reAsm; }`), giving `-1`. In Perl `-1` is true, so the loop continues, and every later iteration decrements further (`-2`, `-3`, …): the counter never returns to 0. The loop then ends only if the selected target becomes empty. In the M2 pilot, F2, F3 and F4 repeated one identical iteration 916–1,052 times until their 1-hour Slurm limit (jobs 179902, 179903). The upstream `genomicepidemiology/ARGprofiler` script has the same loop.

## Why the correction is minimal and correct

The decrement now happens only while the budget is positive:

- **No improvement:** `$reAsm` is set to 0 and stays 0, so the loop ends after this iteration: the intended saturation stop.
- **Improvement:** at the decrement `$reAsm >= 1` always holds (it starts at `iter >= 1`, is only lowered here, and the loop runs only while it is non-zero), so the condition is true and the original decrement happens unchanged. A run in which `readCountAln` rises in every iteration therefore executes exactly the same commands as the original and stops after `iter` loop iterations (1 + `iter` assemblies).
- **Empty target** and **`iter < 0`** (no decrement at all) are unaffected.

So the two scripts differ only from the first iteration without improvement onwards: the original continues forever, the comparator stops there. Everything before that point, every command, parameter and output file name, is identical.

## Use

`argextender legacy run --script human_microbiome_stopfix …` (optionally `--instrumented`; the instrumentation patch applies unchanged). The run manifest records the script name and checksum. Results from this comparator are labelled as such and never reported as the historical baseline.

# Fixed-rounds Perl comparator

`targetAsm_fixed_rounds.pl` is **not** the baseline either. It is the vendored human-microbiome `targetAsm.pl` with **one line commented out**, added 2026-11-02 for the CAMI benchmark so that the original script runs the same fixed number of rounds as the Python strategies (D33). The exact change is `../patches/fixed_rounds.patch` (`tests/test_legacy_fixed_rounds.py` checks that applying it to the vendored script reproduces this file byte for byte).

| File | SHA-256 |
|---|---|
| `targetAsm_fixed_rounds.pl` | `fa9eef29624cb5a3dd9cbaa9e1c9f79ab789778af83a8f6ca7fa3447c547eacc` |

```diff
 		} else { # no improvement
-			$reAsm = 0;
+			# $reAsm = 0;  # fixed rounds: no saturation stop
 		}
```

With the saturation stop gone, `$reAsm` only counts down from `iter`, so the script runs exactly 1 + `iter` recruitment/assembly rounds (`iter = 14` gives 15), whether or not the summed `readCountAln` improves; it still ends early if the selected target becomes empty. `iter < 1` would never stop and is rejected by the harness. Where every round improves, it executes exactly the same commands as the vendored script. Everything else (KMA and SPAdes commands, selection, outputs) is unchanged.

`argextender legacy run --script human_microbiome_fixed_rounds --iter 14 …`; results are labelled with the script name and checksum in the run manifest.
