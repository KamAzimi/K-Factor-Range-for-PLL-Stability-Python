# K-factor range script

`kfactor.py` finds the range of the K-factor that keeps a grid-following
inverter-based plant synchronized during faults, and recommends one setting for
all the faults in a study. It is a single Python file with no graphical
interface.

## Quick start

You need Python 3.9 or newer and NumPy. Open a terminal in this folder and run:

```
pip install -r requirements.txt
python kfactor.py plant_240MVA.json
```

The script prints the range of every fault, then the result for all of them:

```
Common range:   K >= 1.20
Recommended K:  1.35 (covers 25 of 25 faults)
```

To save the ranges as a table, add `--csv`:

```
python kfactor.py plant_240MVA.json --csv ranges.csv
```

## Study your own plant

Copy `plant_240MVA.json`, change the values in a text editor, and run the script
on your copy. The table under **Inputs** explains every value. `grids` and
`operating_points` are lists: add entries to check every fault on several grids
or dispatches together.

`plant_340MVA.json` is a second example, where no single K fits every fault.
Both examples enter the pre-fault voltage, so update it when you change the grid
or the plant, or set `vpre_mode` to `estimate`.

## Use it from Python

```python
import json
import kfactor

case = json.load(open("plant_240MVA.json"))
case["plant"]["imax"] = 1.1                   # change any input

result = kfactor.solve_case(case)
print(result["common_range"])                 # max is None when there is no upper end
print(result["selected_k"])
```

To sweep the fault location for one fault:

```python
fault = {"type": "ABCG", "m": 0.1, "rf": 5}
grid, dispatch = case["grids"][0], case["operating_points"][0]

for m in (0.1, 0.3, 0.5, 0.7, 0.9):
    r = kfactor.solve_sweep_point(case, fault, grid, dispatch, "m", m)
    print(m, kfactor.range_text(r))
```

Replace `"m"` with any name in `kfactor.SWEEPS`, such as `"rf"` for the fault
resistance or `"n"` for the number of units.

## Where each step is in the script

| Section | Main functions | What it does |
| --- | --- | --- |
| 1. Inputs | `plant_impedance`, `prefault_voltage` | Reads and checks the inputs |
| 2. Fault circuits | `fault_coefficients` | Voltage coefficients of the four fault types |
| 3. Range of K for one fault | `solve_balanced`, `solve_unbalanced` | Closed-form sweep for three-phase faults; sequence circuits solved at each K and PLL angle for the others |
| 4. One setting for all faults | `combine`, `solve_case` | Common range, margins and recommended K |
| 5. Sweeps | `solve_sweep_point` | Repeats one fault with one input changed |

## Reading the results

- **K >= 1.20** means the range has no upper end.
- **(checked up to 6)** means every tested K above the lower end is admissible,
  up to the largest K tested.
- **Common range: none** means no single K fits every fault. The recommended K is
  then the lowest one that covers the most faults, and the rest are listed.

A K inside the range means that a stable operating point exists during the fault.
It does not prove that the plant reaches that point, so confirm the setting with
a time-domain simulation.

## Inputs

Impedances are in per unit on the system base unless the table says otherwise. Currents are in per unit of the
plant rating. The last column gives the names in the case file.

| Input | Meaning | Case file |
| --- | --- | --- |
| Bases | System base (MVA) and voltage base (kV) | `system`: `sbase`, `vbase` |
| Grid | Thevenin voltage, and positive-, negative- and zero-sequence impedance at the point of interconnection | `grids`: `vth`, `r1`, `x1`, `r2`, `x2`, `r0`, `x0` |
| Tie-line | Sequence impedances of the line from the plant to the grid | `line`: `r1` to `x0` |
| Inverter units, rating | Number of units, and the rating of each (MVA) | `plant`: `n`, `su` |
| Current limit | Largest current of an inverter | `plant`: `imax` |
| Plant impedance, by component | Used when `zeq_mode` is `components`. Collector resistance and reactance on the system base; unit transformer reactance on the unit rating; plant transformer reactance on its own rating (MVA) | `plant`: `rclc`, `xclc`, `xt1`, `xt2`, `st2` |
| Plant impedance, total | The same impedance entered directly. It does not change with the number of units | `plant`: `req1`, `xeq1`, `req0`, `xeq0`, with `zeq_mode` set to `total` |
| Terminal voltage | Voltage before the fault. Set `vpre_mode` to `enter` to use `vpre`, or to `estimate` to calculate it from P and Q | `operating_points`: `vpre_mode`, `vpre`, `p`, `q` |
| Reactive-current offset | Reactive current supplied before K adds to it | `operating_points`: `iq_offset` |
| Grid-code range | Range that the grid code allows. A recommendation outside it is flagged | `control`: `kgc_min`, `kgc_max` |
| Settable range | Range that the plant accepts. Use `null` for no limit | `control`: `kset_min`, `kset_max` |
| Negative- to positive-sequence K | Ratio of the two K-factors. Zero switches negative-sequence current off | `control`: `k_ratio` |
| Negative-sequence current angle | Angle by which this current leads the negative-sequence voltage, 90 to 100 degrees | `control`: `angle_neg` |
| Margins | Distance kept from the lower and upper end of a range | `settings`: `eps_l`, `eps_u` |
| Least slack at the current limit | An operating point with fully reactive current counts only if at least this share of the grid's contribution is left | `settings`: `slack_min` |
| Resolution | Step and largest value of K, and step of the PLL angle | `settings`: `k_step`, `k_search_max`, `angle_step` |
| Faults | Type (`ABCG`, `AG`, `BC`, `BCG`), location from 0 at the plant to 1 at the grid, and resistance in ohms. Set `on` to `false` to skip a fault | `faults`: `type`, `m`, `rf`, `on` |

The plant treats the three phases alike, so a fault on other phases of the same
type gives the same range.

## What the model covers

The tool describes a generic plant that gives priority to reactive current, uses
the rest of its current limit for active current, and applies one K at all
voltages. It needs no PLL parameters. A commercial inverter may limit or share its
current differently, and its range can then differ.

## License

MIT. See `LICENSE`.
