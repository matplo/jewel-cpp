# Experimental antenna-plane kernel

The native event runners can bias the azimuth of a final-state splitting around the plane defined by its parent and its original sister prong. The kernel is spin independent and disabled by default. It acts at the existing azimuth draw, after the daughter masses, splitting fraction and transverse momentum magnitude have been selected. It uses the same random draw and leaves the azimuth-integrated splitting probability fixed at that decision. The ensuing cascade and reconstructed selection can change.

The trial density is proportional to `1 + 2*v2*cos(2*(phi - axis))`. The reference axis is the original sister momentum projected into the splitting parent's transverse plane. Positive coefficients favor alignment, and negative coefficients favor perpendicular planes.

| Runner option | Purpose |
|---|---|
| `--antenna-plane-v2 V2` | Signed maximum harmonic in [-0.5, 0.5]. Zero is the default. |
| `--antenna-plane-qhat Q` | Phenomenological reference transport coefficient at T = 0.4 GeV, in GeV²/fm. Defaults to 1. |
| `--antenna-plane-trace` | Export per-split kernel diagnostics in the full JSONL shower record. This can be used with zero strength. |
| `--antenna-plane-positive-control` | Use the input harmonic for eligible splits with positive exposure. This bypasses kinematic dilution for the sensitivity check. |

With the exposure model, the effective coefficient is `V2 * Qform² / (Qform² + k_perp²)`. The formation exposure integrates `Q * (T/0.4 GeV)^3` along the chord from the original prong's birth vertex to its successor split vertex in the event frame. The simple-medium temperature already includes its density profile and temperature cutoff. The chord and scalar transport profile are approximations. This transport coefficient is an input to the azimuth model and does not add kicks to JEWEL's existing scattering kernel.

The scheduler uses the committed history available when it forms the successor. For the same initial dipole, a transfer passing JEWEL's resolution check is counted only if an individual collision is applied and its history survives rollback. A committed individual collision without a matching resolution decision is recorded as unclassified. Either history disables the modulation if it precedes the successor. Coherent scattering preserves the original prong reference. The model uses the stock scheduler, whose future decisions on the sister branch are unavailable at the current splitting. The trace's `no_committed_resolution` label describes that available history.

For a medium run with the usual cards, append `--antenna-plane-v2 0.35 --antenna-plane-trace` for a diagnostic exposure run. Use `--antenna-plane-trace` alone for the zero-strength comparison. The trace records the dipole and prong IDs, harder or softer branch, successor time, exposure, splitting transverse momentum, applied harmonic, reference and drawn azimuths, and resolution classification. Use the full record for tracing and compute the truth harmonic as `cos(2*(phi_rad-axis_rad))`.

## Truth-level pilot

The comparison used 400 attempts per mode in Glauber-weighted 0–10% Pb–Pb
at 5.02 TeV, seed 2600612, CT14nlo/0, a 20–100 GeV hard window with power-5
bias, native MPI, and recoils off. Start with the common jet RAA cards and
add `--keep-recoils off --angular-ordering 0`. Omit `--compact-hadrons` to keep the full record and use the 0–10% Glauber CSV from the jet RAA validation. The baseline and
kernel build used the same Pythia8 and LHAPDF wheels.

The table uses live final-state shower splits with positive formation
exposure and no committed resolution or unclassified interaction in
the available history. It reports the azimuth relative to the antenna
axis at the splitting decision, before jet finding or grooming. Means
use hard-event weights and uncertainties cluster by event.

| Mode | Accepted events | Eligible splits | Applied mean harmonic | Measured mean cosine ± 1 SE |
|---|---:|---:|---:|---:|
| Zero strength, trace only | 400 | 2,575 | 0 | −0.028 ± 0.043 |
| Exposure, maximum harmonic 0.35 | 400 | 2,661 | 0.147 | 0.198 ± 0.034 |
| Positive control, harmonic 0.35 | 399 | 2,587 | 0.350 | 0.381 ± 0.036 |

In the exposure run, the measured harmonic minus the event-weighted applied
coefficient was 0.051 ± 0.035. In the positive control it was
0.031 ± 0.036. The positive control discarded one cascade. The hard
input, hard weight and impact parameter agreed across modes on jointly
accepted attempts.

The explicit off run matched the unmodified `v0.2.1` output byte for byte.
With tracing alone the physical records still matched. The vacuum and
zero-interaction checks (80 attempts each) also matched their baselines
after removing diagnostic fields, with the positive control requested.
An initial ANGORD=1 trial stopped with an unknown shower particle ID in both
the unmodified baseline and the new runner. The completed pilot used ANGORD=0.

## Three-mode reconstruction checkpoint

The matched aliceros run uses Glauber-weighted 0–10% Pb–Pb at 5.02 TeV,
recoils off, ISR-only hard events and ANGORD 0. It tests trace-only off,
exposure (`--antenna-plane-v2 0.35 --antenna-plane-qhat 1`), and the same
settings with `--antenna-plane-positive-control`. Add
`--antenna-plane-trace` to all three full-record outputs.

Each mode uses four nonoverlapping hard-scale strata (20–60, 60–85,
85–150, and 150–500 GeV) with bias powers 5, 6, 1, and 0. There are 2,000
hard attempts per shard per mode and stratum. The completed checkpoint used
four shards per stratum (32,000 attempts per mode). Strata were combined using
the generator cross sections and the full hard-attempt weights. The complete
hard-event record, hard weight, and Glauber geometry agreed for 31,969
fixed-control/off pairs and 31,962 exposure/off pairs. Event-bootstrap draws
were shared only across verified pairs within each stratum. Each mode retained
its own jet selection.

The primary contrast is **fixed control minus off** in hadron-level
C/A softer-branch ⟨cos(2ΔΨ)⟩, inclusive in first-split formation time,
for anti-`k_t` jets with `R=0.4`, `90 ≤ pT < 110 GeV/c`, and `|y| < 2`.
Follow the harder branch to the first split with `z_g > 0.2`. For each
daughter, test whether its immediate successor also passes `z_g > 0.2`.
The formation-time bin edges are 0, 0.3, 0.7, 1.5, 3, 7, and ∞ fm/c.
The target paired bootstrap standard error was 0.036, which gives
about 80% power for a contrast of 0.10 at two-sided 5% under a normal
approximation.

- **Generator truth.** For each eligible daughter branch, compare the
  measured azimuth harmonic with its weighted mean applied coefficient.
- **Parton jets.** Apply the reconstruction and grooming cuts before
  hadronization. Record |ΔΨ|, the harmonic, pass fractions, and truth-match
  coverage for both successors.
- **Hadron jets.** Repeat after hadronization with the same cuts. Use
  generalized `k_t` (`p=0.5`), jets where both successors pass, and
  `z_g,1 > 0.4` on the original selected split as cross-checks.

The generator diagnostic uses the sampled azimuth and the antenna reference.
The jet observable uses the angle between two reconstructed splitting planes.
Selection and truth-match coverage help interpret the comparison across levels.

### Checkpoint results

The primary hadron-level softer-branch contrast was **−0.0089** with paired
event-bootstrap **SE 0.0334** and a **95% interval of [−0.074, +0.055]**. It
met the SE target and the interval included zero. The exposure-minus-off
contrast for the same selection was −0.022 [−0.073, +0.046]. The
generalized-`k_t` and both-pass cross-check intervals also included zero.

| Hadron-level C/A softer branch | Off | Exposure | Fixed control |
|---|---:|---:|---:|
| Weighted successor pass fraction among first-pass jets | 45.1% | 43.7% | 47.7% |
| Raw passing pairs | 2,020 | 1,966 | 1,949 |
| Effective passing count | 888 | 919 | 604 |

At eligible generator vertices, the fixed control measured
⟨cos(2(φ−axis))⟩ = 0.339 on the harder branch and 0.346 on the softer
branch, with 0.350 applied on both. The table below uses the angle between
splitting planes. Generator truth pairs use stored daughter momenta and the
truth-parent acceptance and both `z_g` cuts. The parton and hadron rows use
reconstructed C/A pairs. All rows show fixed control minus off with central
95% event-bootstrap intervals.

| Level | Harder branch | Softer branch |
|---|---:|---:|
| Selected generator truth pairs | +0.215 [+0.096, +0.344] | −0.028 [−0.310, +0.197] |
| Parton C/A jets | +0.037 [−0.077, +0.152] | +0.088 [−0.043, +0.214] |
| Hadron C/A jets | +0.008 [−0.057, +0.075] | −0.009 [−0.074, +0.055] |

The softer-branch contrast was already unresolved at the selected truth-pair
level. The harder-branch contrast was resolved at truth-pair level and had
an interval spanning zero after reclustering. Under the existing unique-match
rule, fixed-control C/A jets recovered 7 of 728 softer truth pairs at parton
level and 0 of 728 at hadron level. That coverage leaves the contribution of
hadronization undetermined. The inclusive measurement constrains a contrast
of magnitude 0.10 for this selection. **The full strength scan remains paused.**

The full checkpoint report and machine-readable outputs are in
`/data/ploskon/jewel-angord/antenna-checkpoint/report/` on aliceros.
See `decision-04.json`, `response.parquet`, `recovery.parquet`, and
`precision.parquet` for the decision, contrasts, match counts, and per-bin
precision.

### Softer-branch truth-pair cutflow

The diagnostic reused all 48 saved aliceros shards. It measures the
split-time trace harmonic ⟨cos(2(φ−axis))⟩ at each cumulative stage.
The first and successor links were valid for every traced softer entry.
The kinematic cuts use the stored truth momenta from the checkpoint.
Means use the checkpoint weights and verified event pairing. The table
shows fixed control minus off with paired 95% event-bootstrap intervals.
The raw counts refer to the inclusive traced sample. Kernel eligibility
requires positive exposure and no prior committed individual interaction
classified as resolved or unclassified.

| Cumulative selection | Raw entries, off / fixed | Inclusive contrast | Eligible-only contrast |
|---|---:|---:|---:|
| All traced softer successors | 174,436 / 174,246 | +0.111 [+0.095, +0.128] | +0.340 [+0.306, +0.377] |
| First-parent `90 ≤ pT < 110 GeV/c` | 12,534 / 12,619 | +0.135 [+0.107, +0.162] | +0.353 [+0.307, +0.399] |
| First-parent `\|y\| < 2` | 11,022 / 11,107 | +0.149 [+0.118, +0.178] | +0.358 [+0.310, +0.404] |
| First-daughter `ΔR < 0.4` | 5,521 / 5,589 | +0.170 [+0.110, +0.222] | +0.337 [+0.283, +0.396] |
| First split `z_g,1 > 0.2` | 2,157 / 2,191 | +0.155 [+0.034, +0.252] | +0.335 [+0.247, +0.426] |
| Successor `z_g,2 > 0.2` | 746 / 728 | −0.045 [−0.309, +0.170] | +0.235 [+0.088, +0.381] |

Adding the successor cut changed the inclusive contrast by **−0.200 [−0.363, −0.035]**.
The weighted eligible fraction in fixed control fell from 54% to 44%.
The inclusive fixed-control sample finished with 728 raw entries and about
97 effective entries. The contrast remained positive among eligible pairs
passing both cuts. For exposure minus off, the inclusive trace contrast
changed from +0.083 [+0.011, +0.161] after the first
split to −0.055 [−0.140, +0.033] after the successor cut.

#### Split-time azimuth check

On the fully selected inclusive sample, the trace contrast was
−0.045 [−0.309, +0.170], and the harmonic from the angle between the two
stored planes gave −0.028 [−0.310, +0.197].
The paired difference (stored-plane contrast minus trace contrast) was
+0.017 [−0.034, +0.072]. These observables use different reference planes.

To isolate the successor azimuth, the diagnostic kept the stored first plane
and successor parent direction and rebuilt the successor plane from the
traced split-time azimuth. Its harmonic agreed with the stored-plane result
to numerical precision. The successor plane, transverse momentum at the
split, and projected sister reference agreed with the trace within the
diagnostic tolerances on all 2,189 selected pairs across the three modes.
The event records lack complete split-time four-vectors at both vertices,
so the check covers the successor azimuth in the stored frame. The largest
observed inclusive loss occurs when applying the successor cut to the trace
harmonic. **The full strength scan remains paused.**

The diagnostic script and summary are in
`/data/ploskon/jewel-angord/antenna-checkpoint/truth-pair-diagnostic/`
on aliceros (`truth_pair_diagnostic.py` and `summary.json`).

### Softer-successor threshold comparison

This follow-up reprocessed the saved 64,000-attempt-per-mode checkpoint
(96 shards) with the same kinematic cuts, first-split requirement
`z_g,1 > 0.20`, and formation-time bins. Only the minimum `z_g,2`
of the immediate softer successor varied. The 0.20 results reproduced
the frozen checkpoint. The tables show differences in
⟨cos(2ΔΨ)⟩ with pointwise paired 95% event-bootstrap intervals,
inclusive in formation time.

| Successor threshold | Fixed minus off, inclusive truth | Fixed minus off, eligible truth | Fixed minus off, parton C/A | Fixed minus off, hadron C/A |
|---:|---:|---:|---:|---:|
| 0.10 | +0.086 [−0.019, +0.167] | +0.260 [+0.182, +0.334] | −0.006 [−0.089, +0.077] | −0.046 [−0.090, −0.005] |
| 0.15 | +0.089 [−0.046, +0.188] | +0.284 [+0.193, +0.365] | −0.027 [−0.115, +0.066] | −0.041 [−0.090, +0.003] |
| 0.20 | +0.045 [−0.123, +0.167] | +0.252 [+0.145, +0.346] | −0.017 [−0.120, +0.080] | −0.050 [−0.103, +0.001] |

| Successor threshold | Exposure minus off, inclusive truth | Exposure minus off, parton C/A | Exposure minus off, hadron C/A |
|---:|---:|---:|---:|
| 0.10 | +0.040 [−0.011, +0.086] | −0.022 [−0.091, +0.056] | −0.042 [−0.083, −0.005] |
| 0.15 | +0.051 [−0.007, +0.101] | −0.027 [−0.102, +0.062] | −0.046 [−0.088, +0.002] |
| 0.20 | +0.042 [−0.024, +0.097] | −0.040 [−0.116, +0.050] | −0.049 [−0.096, −0.001] |

The eligible truth contrast stayed positive in fixed control across all
three cuts. At hadron level, loosening the cut to 0.10 lowered the C/A
fixed-control SE from 0.026 to 0.021. The paired change from 0.20 to 0.10
was **+0.003 [−0.029, +0.036]**.
With generalized `k_t` (`p=0.5`), parton and hadron intervals included
zero for both active modes at each threshold. The C/A interval at 0.10 is
pointwise across the thresholds and reclusterers.
**The full strength scan remains paused.**

The analysis script and full summary, including formation-time bins,
effective counts, and pass fractions, are in
`/data/ploskon/jewel-angord/antenna-checkpoint/successor-cuts-008/`
on aliceros.

[Interactive collaborator slide](antenna-plane-slide.html) ·
[Original slide at commit b335749](https://github.com/matplo/jewel-cpp/blob/b335749e9b030deba8fd3f33ca224cadb4a8859e/docs/antenna-plane-slide.html)
