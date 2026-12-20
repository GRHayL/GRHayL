# StellarCollapse table cleaner

`adjust_and_clean_table.py` prepares a StellarCollapse-format HDF5 equation-of-state
table, as written by the producer (EOSmaker/Hempel, SRO, or the LS220 table from
stellarcollapse.org), for GRHayL's tabulated EOS. It

- repairs the node values that break GRHayL's temperature inversions or
  causality: log energy or entropy not strictly increasing in temperature,
  `dedt <= 0`, nonfinite derivatives, the EOSmaker top-temperature `dpderho`
  bug, and the LS220 `munu` offset;
- where a low- or high-temperature energy repair takes a stretch of a
  temperature ray off a second solution of the producer's model, moves the
  pressure, chemical potentials and composition of that stretch with the
  energy, when the tests of repair 1 accept the move;
- recomputes `cs2` and `gamma` from the sound-speed identity, with a projection
  of the bulk modulus onto `1e-14 <= c_s,rel^2 <= 1 - 1e-12`;
- optionally removes the energy shift by redefining the baryon rest mass;
- copies every other value bitwise, and writes a record of every change and of
  every thermodynamic relation it does not enforce.

GRHayL interpolates `logpress`, `logenergy` and `entropy` separately and
trilinearly, so the first law and the Maxwell relations cannot hold exactly
between nodes whatever the node values are. The tool therefore enforces the
relations that can hold exactly at the nodes, enforces the monotonicity and
causality that GRHayL's inversions need, and measures the rest, input against
output.

The first version of this script (by Leonardo Werneck, based on
`stellarcollapse.py` by David Radice in the FreeTHC `thcextra` repository)
relabeled the rest mass and capped `cs2`. It left `dedt`, `dpderho` and
`dpdrhoe` in the old rest-mass units, left `gamma` inconsistent with the new
`cs2`, and did not read `have_rel_cs2`.

## Input

Give the producer's raw table. The tool refuses a table that it has already
cleaned (one that contains `/grhayl_stellarcollapse`). A table produced by the
first version of this script (`*_adjusted.h5`) cannot be recognized. It stores
`energy_shift = 0`, so the tool applies no rest-mass transform to it and keeps
its `dedt`, `dpderho` and `dpdrhoe` in the producer's rest-mass units (relative
error `1 - k`: 0.14% for SFHo, 0.99% for LS220, 2.13% for SLy4 and NRAPR); it
recomputes `cs2` from them, integrates the edge-block heat (repair 1) with a
wrong `kappa` (relative error `1 - k` for SFHo and LS220, 1.28% for SLy4 and
NRAPR), writes a wrong `mass_factor`, decides the branch switches of repair 1
with that energy (first-version LS220: 19 runs moved, against none from the raw
table), and passes every check. A least-squares baryon mass in the record near
`k m_u` or `k m_n` (for example 930.17 MeV for SFHo) identifies such a table;
replace it by the producer's raw table.

The input must contain, as hard links to datasets without virtual or external
storage:

- `pointsrho`, `pointstemp`, `pointsye`: integers, shape `()` or `(1,)`, equal
  to the axis lengths;
- `logrho`, `logtemp`, `ye`: floating, strictly increasing, and uniform within
  the GRHayL loader's tolerance (1e-8 of a cell index, on the stored axes and on
  the axes as the loader converts them); at least 5 density and 5 temperature
  points (the relation measurements with a doubled stencil need 5) and 2
  electron-fraction points, with at most `INT_MAX/20` nodes (the GRHayL loader
  rejects other tables);
- `energy_shift`: integer or floating, shape `()` or `(1,)`, finite,
  `0 <= energy_shift < c^2`;
- the 19 fields `Abar`, `Xa`, `Xh`, `Xn`, `Xp`, `Zbar`, `cs2`, `dedt`,
  `dpderho`, `dpdrhoe`, `entropy`, `gamma`, `logenergy`, `logpress`, `mu_e`,
  `mu_n`, `mu_p`, `muhat`, `munu`: floating, shape `(N_Ye, N_T, N_rho)`;
- optionally `have_rel_cs2`: integer, 0 or 1 (absent means 0, as in the loader).

Chunked and compressed storage, scalars of shape `()` or `(1,)`, any integer
type for the point counts and `have_rel_cs2`, and any floating type for the
axes and fields are accepted; every value is converted to float64 on reading.
`cs2`, `gamma`, `dedt`, `dpderho` and `dpdrhoe` may be nonfinite (they are
recomputed); every other field must be finite.

## Run

```sh
python3 -m venv stellarcollapse-venv
stellarcollapse-venv/bin/python -m pip install -r tools/stellarcollapse/requirements.txt
stellarcollapse-venv/bin/python tools/stellarcollapse/adjust_and_clean_table.py TABLE.h5 \
    [--output OUTPUT.h5] [--energy-reference {remove-shift,keep-shift}] \
    [--baryon-mass-mev M] [--repair-pressure] [--check]
```

- `--output`: default `TABLE_adjusted.h5` beside the input. The tool refuses an
  existing output, a missing output directory, and an output equal to the input.
  It writes a temporary file in the output directory, validates the reopened
  file, and publishes it with `os.link`; on any failure before publication the
  temporary file is removed and the output does not appear.
- `--energy-reference remove-shift` (default): redefine the baryon rest mass so
  that `energy_shift = 0` (see below). `keep-shift` leaves density, energy and
  derivative units unchanged.
- `--baryon-mass-mev M`: replace the detected rest-mass reference `m_ref` (in
  MeV, finite and positive).
- `--repair-pressure`: also make `logpress` strictly increasing in temperature.
- `--check`: validate a producer's table and print the input half of the record
  and the result of each check. Nothing is written; a failed check is reported,
  not an error.

Exit status: 0 on success, with the record printed as JSON on standard output;
1 on a validation, repair or input/output failure, with the message on standard
error; 2 on a command-line error.

## Notation

The table stores rest-mass density `rho` in g/cm³, pressure `P` in dyn/cm²,
and specific energy `eps` and `eps_0 = energy_shift` in erg/g. The logarithms
`logrho`, `logpress` and `logenergy` use base 10, with
`E = eps + eps_0` for `logenergy`. The squared speed `cs2` uses cm²/s².
The temperature `T` and chemical potentials `mu_e`, `mu_n`, `mu_p`, `muhat`
and `munu` use MeV. Entropy `s` is in units of `k_B` per baryon.
For baryon mass `m_b`, `kappa = MeV/m_b` converts `T ds` to erg/g.

## Repairs, in order

### 1. Entropy and energy along temperature

Along every temperature ray `v_0 ... v_(N-1)` that has an interval with
`v_(j+1) - v_j < delta_j`, the tool applies a strict isotonic regression with
per-interval steps

```text
delta_j = 64 * eps_mach * max(1, |v_j|, |v_(j+1)|)          eps_mach = 2^-52
c_0 = 0,  c_(j+1) = c_j + delta_j
v      <- PAVA(v - c) + c      (equal weights; a one-node pool keeps v_j bitwise)
```

first to `entropy`, then to `logenergy`. In exact arithmetic this gives the
least-squares change for the specified steps. A large entropy spike can raise
a pool so far that a step between two small raw values rounds to zero. The
tool checks the same margin at the fitted values, allowing two ulps at the
larger fitted magnitude for rounding. Where the gap falls short by more, it
raises that interval's step to the fitted margin plus two ulps if larger
and repeats the fit once on the original ray. It checks strict order after
repair.

The step provides a floating-point margin. GRHayL's loaded
`ln E = logenergy*ln(10) + ln(CGS_TO_CODE_ENERGY)` rounds
each value by about 7e-15, against a step of about 6.5e-13, so strict order
survives loading. A strictly increasing nodal ray
already gives a strictly increasing trilinear interpolant, so the root is
bracketed and unique. Where adjacent loaded values differ by less than the
root-finder tolerance `1e-10 |ln E|`, every temperature in the cell passes the
root finder's test; lifting the spacing to that tolerance would make the
returned temperature depend on the lifted values without determining it
physically. The record counts these narrow intervals instead.

For energy, contiguous nodes in multi-node pools form a block `a..b` with
singleton anchors `L = a-1` and `R = b+1` where present. A pooled midpoint
that happens to equal its input still belongs to the block. A block touching
a raw interval with `v_(j+1) - v_j <= 0` is a violation block.
In violation blocks with both anchors
inside the table, the regression's flat values are replaced by a fill that
distributes the anchors' log-energy change in proportion to the first-law
increments:

```text
w_m  = T_L,m * (s_(m+1) - s_m),   T_L,m = (T_(m+1) - T_m) / ln(T_(m+1)/T_m),  m = L..b
X    = max(v_R - v_L - sum_m delta_m, 0)
v_j  = v_L + sum_(m=L)^(j-1) [delta_m + X * w_m / sum w]                   j = a..b
```

The fill can reduce the temperature slope of `ln E` enough to make pressure
fall under adiabatic compression. For each two-anchor block the cleaner
evaluates the trilinear interpolants at the centers of all adjacent cells,
including those at the anchors and on either side in density and `Y_e`.
With `p = ln P`, `e = ln E` and subscripts `r,t` denoting partial derivatives
with respect to `ln rho, ln T` at fixed `Y_e`, the first law gives

```text
Gamma = p_r + p_t (P/(rho E) - e_r) / e_t .
```

If restoring that block's regression values makes a nonpositive `Gamma`
positive, the cleaner tries a blend in log energy. It halves the weight
of the fill, starting at one half, until a cell recovers positive stiffness.
Both anchors stay fixed. The cleaner discards the adjustment if it loses
positive stiffness in another adjacent cell, makes a resolved loaded energy
interval narrower than the inverse tolerance or turns a positive enthalpy
increment `Delta E + Delta P/rho` nonpositive. If no safe improvement is
found it keeps the original fill.

A violation block at the lowest or highest temperature has one anchor inside
the table. Its flat regression values are replaced by the first law along
temperature, integrated from that anchor, with every interval kept at least
`delta_j`:

```text
H_m = kappa * T_L,m * (s_(m+1) - s_m)                               (erg/g)
L < 0:     v_j = min(log10(10^v_(j+1) - H_j), v_(j+1) - delta_j),   j = b..a
R > N-1:   v_j = max(log10(10^v_(j-1) + H_(j-1)), v_(j-1) + delta_(j-1)),
                                                                    j = a..b
```

`H_m` is the heat `T ds` per unit mass, so wherever `delta_j` does not bind,
`E_(j+1) - E_j = kappa T_L,j (s_(j+1) - s_j)` holds to rounding. This fill uses
`kappa` and so depends on `m_ref` (see "Baryon-mass reference"); the interior
fill uses only the proportions of `T_L * delta s`. If the downward integration
reaches `E <= 0`, the tool stops with an error; that needs an anchor energy
smaller than the heat `sum H_m` over the block, which none of the measured
tables reaches. A violation block spanning the whole ray has no anchor, and
blocks with only positive steps below the margin also keep the
regression values.

**Branch switches.** An edge fill continues the energy of the anchor's side of
the ray. Where the raw ray switches there between two solutions of the
producer's model, the nodes past the switch would keep the other solution's
pressure, chemical potentials and composition. In every violation block with
one anchor, the tool walks from the anchor toward the table edge with a bound
that starts at the anchor's raw `logenergy`. A node whose raw `logenergy` is at
or below the bound (lower-temperature block; at or above it for a
higher-temperature block) is on the anchor's branch and becomes the bound; any
other node is off the branch. Neighboring off-branch nodes form a run, which
continues from the on-branch node next to it on the anchor side (its source
`i`). The run's switch intervals `S` are the intervals from the source through
the run where raw `logenergy` decreases with temperature. If the two solutions
differ by a free energy that does not depend on temperature, `s`, `(dE/dT)_rho`
and `(dP/dT)_rho` are the same on both, and `E`, `P` and the chemical
potentials differ by offsets that do not depend on temperature. The tool
therefore removes each field's own raw jumps across the switch intervals and
copies the composition of the source:

```text
f_j <- f_j + sum_(m in S, j <= m < i) (f_(m+1) - f_m)     run below its source
f_j <- f_j - sum_(m in S, i <= m < j) (f_(m+1) - f_m)     run above its source
       f = P (linear), mu_e, mu_n, mu_p, muhat;  a nonfinite jump counts as 0
X_j <- X_i                                X = Abar, Zbar, Xa, Xh, Xn, Xp
```

The edge fill puts `E` on the anchor's solution. Across a switch it
adds the heat `kappa T ds` of the repaired entropy. Branch continuation
itself leaves the repaired `s`, `dedt` and `dpderho` alone. Repair 3, item 4
recomputes `dpdrhoe`, and repair 4 sets `munu`. Each continuation formula
removes the entire raw step, including the temperature step that the model
cannot separate from the offset. Across each switch interval the moved fields
therefore agree with their values at the far end up to rounding. Repair 2
can separate these pressure ties. Neither the tie nor its numerical spacing
measures the physical pressure derivative. In SLy4 the temperature step of
`log10 P` next to a switch is at most 1.8e-5, against switch jumps of at least 1.3e-3.

A run is moved only if

- no two of its switch intervals are adjacent: on every solution `E` rises
  with temperature, so two neighboring decreases put the node between them on
  neither of the two solutions;
- every moved `P` is positive;
- `|ln P - ln P_i|` drops at every moved node; and
- the run's largest Euler-relation error `|R - R_ray|` (see "Baryon-mass
  reference"), computed with the filled energy and the repaired entropy, is
  smaller with the moved fields than with the raw ones. `R_ray` is the median
  of `R` with the raw fields over the nodes of the same ray that the energy
  repair left unchanged.

Otherwise the run keeps its raw values. These are comparisons, not thresholds.
A run with two switch intervals crosses three solutions; removing both jumps
removes both offsets (with the temperature steps above) when the solutions'
levels fall monotonically toward the source, as in the 11 such SLy4 runs.
Where a run also has an upward step that is not a switch interval, the nodes
beyond it lose a jump they never had and can end farther from the source than
before; the per-node pressure comparison then rejects the run (one LS220 run).
A smaller such step can pass both tests.
The Euler test uses `m_ref`: SLy4 with `--baryon-mass-mev 931.49410242` (`m_u`
instead of the detected `m_n`) moves 37 of its 45 runs.

In SLy4 the second solution sits at `Y_e` 0.625-0.655, `log10 rho` 13.4-14.2
and `T` up to 0.17 MeV, with heavier nuclei (`Abar` median 224 and up to 406 at
the moved nodes, against at most 88 at their sources). Its energy at
`T <= 0.005 MeV` and `Y_e` 0.635-0.655, where `T s` is below 5e-5 MeV, lies
3.7-7.5 MeV per baryon above the surrounding solution interpolated across it,
so its free energy is higher. All 45 runs are moved (1,896 nodes; `ln P`
changes by up to 0.294 and `muhat` by up to 20.1 MeV). At these nodes the
Maxwell energy-pressure residual has median 3.6e-5 (raw 1.0e-4, edge fill
alone 0.11) and no node more than ten times its raw value (edge fill alone:
1,473), and the largest Euler error is 0.0056 MeV (edge fill alone 7.71 MeV).
At one density next to the transition to uniform matter (`Y_e` 0.625,
`log10 rho` 14.15) the source is uniform matter, and the run's nuclei become
uniform matter (`Abar = 1`). The entropy keeps the second solution's values: at
`Y_e` 0.625 they lie a median 0.015 k_B per baryon from the straight-line
extrapolation in `Y_e` from the two lower rows, against 1.6e-4 on the
surrounding solution. After the move, `log10 P`, `mu_n` and `Abar` lie within
twice the surrounding solution's distance from that extrapolation (before: 590
to 1,600 times). Moving `s` by its switch jump as well raises the edge-filled
SLy4 nodes whose Maxwell entropy-pressure residual exceeds ten times the raw
value from 111 to 1,407.

The accepted runs depend on the producer version. SFHo v1.3 has four
accepted switches. LS220 keeps all 41 of its runs raw.

In the five tables measured, the large energy repairs (up to 0.246 in `ln E` in
LS220 and 0.0995 in SLy4) sit at low temperature near `log10 rho` 13.2-14.2. The
EOSmaker tables were extrapolated linearly in temperature below `T = 0.1 MeV`
(`logtempmin_nuclear = -1.0`) and the LS220 table below `T = 0.06 MeV` (O'Connor
& Ott 2010, Sec. 3.2). Extrapolated values do not satisfy the thermodynamic
relations, so neither the energy nor the entropy there is the true value. In
SLy4 the decreases that reach the lowest temperature at `Y_e` 0.625-0.655 come
from the second solution described under "Branch switches"; the cause of the
other decreases in the SRO tables (SLy4, NRAPR) was not established. The
regression decides which nodes may change;
the fills then give them a first-law shape. An edge fill continues the energy
of the unchanged part of the ray, so it can move a block farther than the
regression did: it raises the largest `ln E` change from 0.187 to 0.246 (LS220)
and from 0.0887 to 0.0995 (SLy4). The tool records the changed nodes per
temperature row and the largest change with its location. Every other value
equals the transformed input bitwise (for `logenergy`, `logenergy - log10 k`;
see repair 5), so comparing the output with the transformed input lists each
changed node. Regenerating such tables from the producer with a lower
extrapolation temperature is the alternative.

### 2. Pressure along temperature (`--repair-pressure` only)

After branch continuation the same regression makes loaded `ln P` strictly
increasing along each temperature ray, including across switch intervals.
As in the CompOSE converter, the minimum step in `log10 P` is the larger
of the floating-point step of repair 1 and
`8e-10 max(1, max_j abs(ln P_code,j)) / ln(10)` on that ray. This separates
adjacent pressures at GRHayL's default root precision. The cleaner checks
the reopened gaps against `1e-10` times the larger absolute loaded endpoint.

The cleaner sweeps from low to high density. Where the fit erases or
reverses a positive density increment, it raises the pressure at that
temperature on the denser ray. The bound in `log10 P` is the fitted value
at the lower density plus its inverse margin times the number of temperature
intervals. A raise propagates to higher temperatures only while needed
to maintain spacing. Each such step uses the larger of the floating-point
step of repair 1 and the inverse margin evaluated at the preceding pressure.

At a cell center, `p_r s_t - p_t s_r` has the sign of the fixed-entropy
pressure slope because the repaired entropy has `s_t > 0`. Raising the hot
corner can turn a positive slope nonpositive along a cooling isentrope.
In that case the cleaner extends the density bound to the next colder
node on the same branch if its fitted density increment is nonpositive.
After the sweep the cleaner compares the slope before and after the fit
at every affected cell center. Any remaining change from positive to
nonpositive stops cleaning.

At fixed density, increasing `P` and `E` give strictly increasing enthalpy in
exact arithmetic. In cold matter both increments can be so small that
`h = 1 + eps + P/rho` in code units rounds to the same double at adjacent
temperatures. Loaded `ln h` is then nondecreasing and the T-from-h inversion
used by Noble2D can return different temperatures for different guesses.
G12 reports these ties. The tool does not further separate cold states
to force distinct enthalpies.

The pressure repair can be large in LS220. `log10 P` changes by up to 0.40
and the Maxwell entropy-pressure residual rises. Without the flag the tool
reports the non-increasing intervals.
Users of LS220-like tables with Noble2D should enable the flag, or use a routine
that finds the temperature from energy or entropy; in the repaired region the
entropy routines (Palenzuela1D_entropy, Newman1D_entropy) behave best (see
Known limits).

### 3. Derivative fields

The stored derivatives are the producer's estimates (analytic for SRO, centered
finite differences for EOSmaker) and are kept bitwise, apart from the rest-mass
transform, except at four defect sets:

1. **`dedt <= 0` or any nonfinite derivative.** There
   `dedt = (E/T) * D`, with `D` the monotone (weighted harmonic mean)
   derivative of `ln E` in `ln T` on the repaired ray, which is positive.
   Only where `dedt`, `dpderho` or `dpdrhoe` is nonfinite are the other two
   also recomputed:

   ```text
   dpderho = (dP/dT)_rho / dedt
   dpdrhoe = (dP/drho)_T - (dP/dT)_rho * (deps/drho)_T / dedt
   (dP/dT)_rho   = (P/T) dlnP/dlnT
   (dP/drho)_T   = (P/rho) dlnP/dlnrho
   (deps/drho)_T = (E/rho) dlnE/dlnrho
   ```

   with second-order differences (centered inside, three-point one-sided at the
   edges). For `(dP/dT)_rho` and its mismatch
   diagnostic, accepted switches split the ray into segments. A two-node
   segment gives a secant. A one-node segment has no estimate and is
   excluded from the mismatch maximum. If a replacement requires that
   missing secant, cleaning stops. Finite stored `dpderho` and `dpdrhoe`
   stay unless a later item replaces them. At some of these nodes
   the repaired energy rises only by the steps `delta_j` (interior blocks where
   the entropy repair also pooled the nodes, so the weights `w_m` nearly
   vanish), and recomputing them gives `|dpderho/rho|` up to 1.16e9 (SLy4),
   which would reach Noble2D's Jacobian. The cost is that some of these nodes
   keep `1 + dpderho/rho <= 0`; the record counts them.
2. **EOSmaker top-temperature row.** EOSmaker computes `dpderho` on the top
   temperature row with the temperature and pressure of the first row. The tool
   compares the stored top-row `dpderho` with both expressions,
   `H = [(log10 P_N - log10 P_(N-1)) / (log10 T_N - log10 T_(N-1))] * P_x / T_x / dedt_N`
   with `x = 1` (the bug) or `x = N` (correct), and selects the one with the
   smaller median of `|stored - H| / max(|stored|, |H|)`. If the two hypotheses
   agree to a median of `128 eps_mach` (one `10^x` evaluation of each of
   `logpress` and `logtemp` per hypothesis carries about `80 eps_mach`), the
   test cannot decide and reports no bug. If the bug is selected, `dpderho` and
   `dpdrhoe` on that row are recomputed with the two-point backward difference
   `(dP/dT)_rho` (the stencil EOSmaker used for the stored top-row `dedt`, which
   is kept) and the density stencils of item 1. A switch in the last interval
   leaves no backward secant on the top branch and stops this correction
   with an error. The tool detects the bug in SFHo, DD2 and BHB_lp.
   SLy4, NRAPR and LS220 pass the top-row check.
3. **Pressure violation blocks and their temperature neighbors**
   (`--repair-pressure` only): `dpderho` and `dpdrhoe` are recomputed with the
   formulas of item 1, keeping `dedt`, with `dlnP/dlnT` the monotone derivative
   on the repaired ray, so `dpderho > 0` there. Accepted switches separate
   the ray into segments for this step. The density correction of repair 2
   also marks raised nodes and their temperature neighbors for recomputation.
   For temperature violations, only nonpositive pressure steps within
   a segment trigger recomputation. The block, its neighbors and the derivative
   stencil stay within that segment, even if a regression pool spans a switch.
   At a segment endpoint the slope is the adjacent secant in that segment.
   This replaces items 1 and 2 at overlapping nodes.
4. **Branch-switch nodes** (repair 1): `dpdrhoe = (dP/drho)_T - dpderho *
   (deps/drho)_T`, with the density stencils of item 1 on the written `P` and
   the filled `E`, and `dpderho` as items 1-3 leave it. `dedt` and `dpderho`
   keep their values, because the model of repair 1 leaves `(dE/dT)_rho` and
   `(dP/dT)_rho` unchanged.

Items 1-3 recompute `dpderho` and `dpdrhoe` together, because `dpdrhoe`
contains `dpderho`; item 4 recomputes only `dpdrhoe`. Derivatives at
energy-repaired nodes with `dedt > 0` are not otherwise recomputed: across
stretches of the repaired ray that rise only by the steps `delta_j`, finite
differences give unbounded `dpderho`. The record gives the ratio of stored
`dedt` to the repaired-ray estimate at those nodes.

### 4. Chemical potentials

`munu` is replaced by `mu_e - muhat` where

```text
|munu - (mu_e - muhat)| > 16 * eps_mach * (|mu_e| + |mu_n| + |mu_p| + |munu|)
```

The bound covers the producers' rounding of `mu_e - mu_n + mu_p`; Hempel and SRO
tables satisfy it everywhere. stellarcollapse.org notes that the LS220 `munu`
"has an erroneous shift"; its 979,200 nodes with `log10 rho >= 8.02` are
replaced. GRHayL's beta-equilibrium `Y_e` uses `munu`. The test uses `mu_e`
and `muhat` after the branch switches of repair 1, so it also replaces `munu`
at branch-switch nodes. `mu_e`, `mu_n`, `mu_p`, `muhat` and the composition
change only at branch-switch nodes; the `muhat` identity and composition
fractions outside `[0, 1]` are recorded, for the input and the output.

### 5. Energy reference and baryon mass

With `k = 1 - eps_0/c^2` (`remove-shift`) or `k = 1` (`keep-shift`) and the new
baryon mass `m_b' = k * m_ref`, the first law, the Maxwell relations and the
Euler relation are unchanged by

| Field | Written as |
|---|---|
| `logrho` | `logrho + log10 k` (`rho' = k rho`) |
| `logenergy` | `logenergy - log10 k` (`E' = E/k`, no cancellation) |
| `energy_shift` | 0 (`remove-shift`) or unchanged |
| `dedt`, `dpdrhoe` | divided by `k` |
| `dpderho` | multiplied by `k` |
| `cs2`, `gamma` | recomputed in step 6 |
| all other fields | unchanged |

`c_s,rel^2`, the bulk modulus and the enthalpy density are invariant.
`remove-shift` is the default because it keeps the densities of tables made by
the first version of this script (bitwise on SFHo, within 1 ulp elsewhere), and
because with `eps_min < 0` GRHayL's atmosphere energy `tau_atm = rho_min*eps_min`
is negative, which makes `ghl_apply_conservative_limits` write NaN momenta for
`tau < 0` at zero magnetic field. With `remove-shift`, `eps' > 0` and `h' > 1`.

### 6. Sound speed and adiabatic index

From the values that are written (`rho' = 10^logrho'`,
`eps' = 10^logenergy' - energy_shift'`, `P = 10^logpress`, and the transformed
derivatives), at every node:

```text
B   = rho' * dpdrhoe + (P/rho') * dpderho          bulk modulus, rho' c_s,N^2
w   = rho' * (c^2 + eps') + P                       enthalpy density
B_p = clip(B, 1e-14 * w, (1 - 1e-12) * w)
cs2 = B_p / rho'          (Newtonian; have_rel_cs2 = 0)
gamma = B_p / P
```

GRHayL divides `cs2` by its specific enthalpy, which recovers `B_p/w`. The
bounds are those of `tools/compose`; the upper margin exceeds the loader's
`cs2` unit conversion and enthalpy rounding by more than 50 times, so every
loaded `cs2` stays below 1. `dpdrhoe` and `dpderho` are never changed by the
projection: Noble2D reads them with the unchanged pressure, and at clamped nodes
they describe the table's own (acausal) `P(rho, eps)`; scaling them makes the
Jacobian disagree with the residual. At unclamped nodes `cs2`, `dpdrhoe` and
`dpderho` satisfy the sound-speed identity to roundoff; at every node
`gamma * P` equals the bulk modulus carried by `cs2`.

`cs2` is always written Newtonian with `have_rel_cs2 = 0`, whatever the input
convention. GRHayL, eosdrivercxx and EOSdriver read this convention correctly,
while EOS_Omni, Spritz (through `EOS_Omni_cs2`) and FreeTHC's importer divide
`cs2` by `h` unconditionally, so they would divide a relativistic `cs2` twice.
Costs: cleaned SRO tables change `have_rel_cs2` from 1 to 0; PyCompOSE then
recomputes `cs2` itself, with a 1e-6 floor and no upper bound; and EOS_Omni,
which divides an interpolated `cs2` by an `h` formed from interpolated
logarithms, can exceed 1 slightly at clamped cells, as it can for EOSmaker
tables.

The identity also replaces the producer's `cs2` where they differ: EOSmaker
characteristic speeds change by up to 26% (99th percentile), and where the two
differ by more than 1% the identity is closer to finite differences at 93-95%
of the nodes.

## Baryon-mass reference and NRPyLeakage

The energy in edge violation blocks (repair 1), through `kappa = MeV/m_ref`,
the values recomputed from that energy in repairs 3 and 6 (`dedt`, `dpderho`,
`dpdrhoe`, `cs2`, `gamma`), the Euler test that decides which branch-switch
runs move (repair 1), and the metadata below depend on the baryon-mass
reference `m_ref`.
The tool detects it from the Euler relation per baryon (MeV)

```text
R = m_b (c^2 + eps) + m_b P/rho - T s - [(1 - Y_e) mu_n + Y_e (mu_p + mu_e)] + Y_e m_e c^2
```

which is constant for the correct `m_b`. The term `Y_e m_e c^2` is needed
because these producers include the electron rest mass in `mu_e` but not in
`logenergy`. For `m_b = m_u` and `m_b = m_n` it takes the median over all nodes
of `|R - median R|` divided by the magnitude of the terms (without `m_b c^2`),
and selects the smaller. Hempel tables and LS220 use `m_u`; SRO tables (SLy4,
NRAPR) use `m_n`. Constants are CODATA 2018: `m_u c^2 = 931.49410242 MeV`,
`m_n c^2 = 939.56542052 MeV`, `m_e c^2 = 0.51099895 MeV`, with exact `c` and MeV.

The record also gives the least-squares baryon mass,
`m_b c^2 = cov(X, Y)/var(X)` over all nodes with
`X = 1 + eps/c^2 + P/(rho c^2)` and
`Y = T s + (1 - Y_e) mu_n + Y_e (mu_p + mu_e) - Y_e m_e c^2`. Compare it with
the selected `m_ref`. A least-squares mass near `k m_u` or `k m_n` means the
input was already relabeled by the first version of this script; replace it by
the producer's raw table (see Input). Give `--baryon-mass-mev` only for a
producer whose baryon mass is neither `m_u` nor `m_n`.

The optional fit uses the centered predictor, omitting the constant one.
For a constant predictor, an unusable centered sum of squares or a nonfinite
slope, `baryon_mass.least_squares_mev` is JSON null and
`least_squares_unavailable_reason` explains why. The reason is null for a
finite fit. The median Euler spreads determine the mass independently.
An undefined spread stops cleaning.

Both `--check` and cleaning require any input `mass_factor` to be a hard-linked,
nonempty real numeric dataset stored locally with finite float64 values.
The report records its flattened values or null when absent.

The output gets a root dataset `mass_factor = k * m_ref` (MeV, float64, shape
`(1,)`) as provenance; no reader of this table layout uses it. NRPyLeakage
computes the baryon number density as `N_A * rho_cgs`, that is with `m_u`. On a
cleaned table its number density is therefore biased by the factor
`k * m_ref / m_u` (for example 0.99858 for SFHo and 0.98719 for SLy4 with
`remove-shift`; `m_n/m_u = 1.0087` for raw SRO tables). Its density unit
constant also differs from the loader's, by the table-independent factor
`1 - 2.13e-4`. The record states both factors; neither is corrected.

## Neural-network con2prim data

A `grhayl_nn_c2p` group (present in some raw SLy4 and DD2 tables) holds a model
trained on the raw table's variables, and GRHayL loads it without checking which
table it came from. The tool does not copy it and prints a warning. GRHayLib
then aborts at initialization on the cleaned table when
`enable_backup_nn_primitive_guess = "yes"` (default `"no"`), because the group
is missing; a model must be trained on the cleaned table.

## Other copied objects

Every other root object of the input (for example Hempel `X3he`, `Xd`,
`timestamp`; SRO `Xl`, `meffn`, `MERGE-src.tar.gz`) is copied unchanged. These
are composition or provenance quantities without per-gram units. At
branch-switch nodes (repair 1) they keep the values of the producer's
solution. Every copied
object, recursively, must be a hard link without virtual or external storage,
and no object may be reachable under two names; otherwise the tool stops. A
copied object holding HDF5 references also stops the tool: HDF5 does not carry
references into another file (the copy holds null references or, inside
compound types, the input file's addresses), and the check of the written file
(G9) refuses every copied reference. An input `have_rel_cs2` or `mass_factor` is
replaced, and the input value recorded.

## Record

The record is written as the JSON string `/grhayl_stellarcollapse/manifest_json`
and printed on success (the printed copy also holds the check results). A
maximum, minimum, median or percentile is taken over finite values; over an
empty set it is `null`. It holds:

- the energy reference, `k`, `energy_shift` in and out, `have_rel_cs2` in, the
  detected and used `m_ref` with both Euler spreads and the least-squares mass,
  `mass_factor`, any input `mass_factor`, and the two NRPyLeakage factors;
- entropy repair: nodes changed, maximum change and its location;
- energy repair, counted on the nodes whose written `logenergy` differs from the
  transformed input (a one-ulp repair can vanish in the rest-mass transform,
  and an edge fill can reproduce the raw value; such a node is then not
  counted, which can split, shorten, remove or reclassify a block):
  violation and spacing-only node counts, interior and edge violation block
  counts (edge including anchorless, whole-ray blocks) and the anchorless
  count, maximum change of `ln E` and its location, nodes changed per
  temperature row, the median first-law residual on the temperature edges of
  the interior and, separately, the edge filled blocks (raw, regression,
  fill), and the median and maximum ratio of stored `dedt` to the
  repaired-ray estimate at repaired nodes with stored `dedt > 0`;
- branch switches: runs moved and kept raw, switch intervals, nodes moved, and
  the largest change of `ln P` and of each moved chemical potential and
  composition field;
- pressure repair (with the flag) records the maximum change of `ln P` and
  counts changed nodes by violation or spacing-only block. Nodes raised
  by the density constraint count as violations. Separating a
  switch tie alone counts as spacing only.
- derivatives: node counts per defect set, the top-row test (both medians and
  the agreement statistic), and at `dedt <= 0` nodes the count inside energy
  violation blocks, `max |dpderho/rho|`, `max (|B1| + |B2|)/w` and
  `max |dpderho * dedt / (dP/dT)_rho - 1|`;
- `munu`: nodes replaced (producer offset and branch-switch nodes) and maximum
  change;
- projection: low and high clamp counts and the maximum `c_s,rel^2` before the
  projection;
- relation residuals, input and output (50th, 90th and 99th percentiles at
  interior nodes, second-order centered differences): the Maxwell
  energy-pressure relation `(deps/dlnrho)_T = [P - (dP/dlnT)_rho]/rho`, the
  first law along temperature `(deps/dlnT)_rho = kappa T (ds/dlnT)_rho`, the
  Maxwell entropy-pressure relation `(ds/dlnrho)_T = -(dP/dlnT)_rho/(kappa rho T)`,
  and over all nodes `|R - median R|` in MeV with the written chemical
  potentials; for the first two also the ratio of
  the residual with a doubled stencil to the residual with the table spacing
  (about 4 means the residual is truncation error);
- recorded only, input and output: loaded `ln E` intervals narrower than the
  root-finder tolerance (absolute gap below `1e-10` times the larger absolute
  endpoint), rays on which loaded `ln E` or `s` (and with `keep-shift` `ln h`)
  changes sign, non-increasing loaded `ln P` and `ln h` intervals,
  `(dP/drho)_T < 0` nodes, nodes with `1 + dpderho/rho <= 0` (the Noble2D
  Jacobian denominator) and its minimum, negative-entropy nodes,
  `P > rho (c^2 + eps)` nodes, and the `munu` identity;
- composition fractions outside `[0, 1]`, `Abar <= 0`, `Zbar < 0` or
  `Zbar > Abar`, and the `muhat` identity, for the input and the output;
- copied objects and dropped groups.

## Validation

The tool closes the temporary output, reopens it, and stops unless every check
passes (G12 only reports):

| Check | Requirement |
|---|---|
| G1 | every written axis, field, `energy_shift`, `have_rel_cs2` and `mass_factor` is finite |
| G2 | `logtemp`, `ye` bitwise equal to the input. `logrho = input + log10 k` to `eps_mach (abs(logrho) + abs(log10 k))`. Axes must be uniform for the loader and point counts must equal the axis lengths. |
| G3 | loaded `ln E`, computed in the loader's order, strictly increasing along temperature |
| G4 | `entropy` strictly increasing along temperature |
| G5 | `dedt > 0` |
| G6 | The relativistic squared speed in units of `c²` (`cs2 rho'/w` for Newtonian input or `cs2/c²` for relativistic input) must be finite and within the projection bounds widened by `64 eps_mach`. The check counts nonfinite values separately from finite values below and above the bounds. |
| G7 | sound-speed identity at unclamped nodes and the nearer bound at clamped nodes, `gamma P` against `cs2`, all to `64 eps_mach` of the term magnitudes (each side takes at most 8 roundings, and `P` and `rho'` recomputed from the written logarithms carry at most `55.3 eps_mach` together); `munu` identity to the bound of step 4 |
| G8 | every transformed field equals its closed form to `4 eps_mach` relative (one multiply or divide, the rounding of `k`, and the `log10 k` addition, doubled for the library `log10`) |
| G9 | every field outside its change set, and every copied object, bitwise equal to the transformed input (`cs2`, `gamma` exempt) |
| G10 | `h > 1` (`remove-shift`) or `h > 0` (`keep-shift`) |
| G11 | every count in the record (change sets, blocks, per-row counts, clamps, branch switches) and both halves of the recorded-only diagnostics equal those recomputed from the input and the written table; the derivative defect sets and the top-row test equal those recomputed from the input, and every changed derivative lies inside them (a recomputed value may equal the stored one bitwise); the branch-switch fields equal the branch switches recomputed from the input, the filled energy before the rest-mass transform (tied to the written energy by G8) and the written entropy; `mass_factor = k m_ref` to `2 eps_mach`; the input mass factor and baryon-mass analysis match the stored report, and the copied-object list matches the file |
| G12 | reports non-increasing loaded `ln P` and decreasing or tied loaded `ln h` intervals. Rounding can leave `ln h` ties even with `--repair-pressure`. These ties do not fail validation. |

With `--repair-pressure`, G11 repeats the temperature fit and density
constraint on the continued pressure and compares every pressure to the
reopened table. It also checks the inverse spacing described in repair 2.

`--check` runs G1, the axis and point-count part of G2, G3-G7, G10 and G12 on
a producer's table, reading `cs2` in the table's own convention, and ignores
the other options. Every raw table measured fails G6.

## Known limits

- GRHayL's temperature inversions accept a root relative to the target. Where
  the target is near zero (loaded `ln E` near 0, that is `eps'` near `c^2`; `s`
  near 0 in SLy4 and NRAPR, which contain `s < 0` below 0.007 MeV; `ln h` near 0
  with `keep-shift`) a call can exhaust its bisection and return
  `ghl_error_table_bisection`, or return a temperature that meets the tolerance
  only to roundoff. No table edit removes this for the energy target; the
  record counts the affected rays.
- Inside the recorded narrow `ln E` intervals the temperature is not determined
  by `eps`, and con2prim routines that find the temperature from energy can
  return inexact primitives there (Palenzuela1D). In the repaired
  low-temperature region, inside and outside those intervals, Newman1D can stop
  with `ghl_error_c2p_max_iter`, mostly at states it recovered inexactly or not
  at all from the raw table. In tests on cleaned LS220 and SLy4 the entropy
  routines recovered most of these states, Palenzuela1D_entropy almost all.
- Repair 3 replaces nonpositive `dedt` and recomputes all three derivatives
  where any is nonfinite. Elsewhere positive `dedt` can still describe the
  producer's energy after a fill. Finite pressure derivatives can also
  disagree with the repaired energy. The EOSmaker top-row correction and
  the pressure repair replace both pressure derivatives on their respective
  sets. Item 4 then recomputes `dpdrhoe` at moved nodes.
  Repair 5 rescales all three derivatives.
- The stiffness checks sample cell centers. They do not establish positive
  compressibility throughout a cell. The energy limiter can leave a
  nonpositive slope when a blend would destabilize a neighbor. Near a
  pressure correction, the centered density stencil can span a pre-existing
  pressure decrease and give a nonpositive bulk modulus. Repair 6 then
  applies the lower bound to the sound speed. The projected sound speed
  can differ from the response of the interpolated fields.
- At branch-switch nodes, entropy, `dedt` and `dpderho` can still reflect
  the producer's second solution, subject to the entropy and derivative
  repairs and the rest-mass transform. Composition is constant along each
  run. Across a switch, repair 1 removes the temperature step in `P` and the
  chemical potentials along with the branch offset.
  Runs that fail the tests of repair 1 keep the raw `P`,
  chemical potentials and composition beside the filled energy (SFHo,
  LS220). At a block at the highest temperature the run's
  solution has the lower energy, so the move puts its nodes on the solution of
  higher free energy; no measured table has such a run. Regenerating the table
  from the producer is the alternative.
- `Unit_Tests/sample_table/Hempel_SFHoEOS_rho222_temp180_ye60_version_1.1_20120817_simple.h5`
  stores `energy_shift = 7` (int32), which does not match the raw SFHo
  `logenergy` it was cut from (raw SFHo has `energy_shift = 1.2755e18 erg/g`).
  Do not use it to judge the energy reference.
