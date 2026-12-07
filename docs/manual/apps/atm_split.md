# atm_split

`atm_split` resamples an existing particle file to a specified number of
particles, optionally perturbing release times and positions. Parent
particles are sampled with replacement, with probabilities proportional to
their mass when `m` is configured, or uniformly otherwise. When mass is configured, parent masses
must be finite and nonnegative, with at least one positive mass.

```bash
./atm_split <ctl> <atm_in> <atm_out> [KEY VALUE ...]
```

The input and output use the [particle file formats](../model-output-data.md#particle-data).
The following parameters control resampling:

| parameter | purpose | default |
|:-----------|:---------|---------:|
| `SPLIT_N` | total number of particles (integer, 1 to NP) | required |
| `SPLIT_M` | total mass assigned to the new particles [kg]; negative values use the input total | -999 |
| `SPLIT_UM` | absolute width of a uniform child-mass perturbation [kg] | 0 |
| `SPLIT_DT` | Gaussian time FWHM [s] | 0 |
| `SPLIT_T0` | time window start [s] | 0 |
| `SPLIT_T1` | time window end [s] | 0 |
| `SPLIT_DZ` | Gaussian vertical FWHM [km] | 0 |
| `SPLIT_Z0` | altitude range start [km] | 0 |
| `SPLIT_Z1` | altitude range end [km] | 0 |
| `SPLIT_DX` | Gaussian horizontal FWHM [km] | 0 |
| `SPLIT_LON0` | longitude range start | 0 |
| `SPLIT_LON1` | longitude range end; LON0 < LON1 | 0 |
| `SPLIT_LAT0` | latitude range start | 0 |
| `SPLIT_LAT1` | latitude range end; LAT0 < LAT1 | 0 |
| `SPLIT_KERNEL` | kernel file name | `-` |

Time and altitude ranges with upper bounds greater than their lower
bounds select uniform sampling instead of Gaussian perturbations. Both
horizontal ranges must be valid to select uniform horizontal sampling.
Horizontal bounds are in degrees on geographic grids and metres on UTM
grids. Gaussian widths are full widths at half maximum (FWHM); the
standard deviation is the specified width divided by 2.3548. Vertical
Gaussian perturbations use a linearized pressure displacement, with
rejection outside −1 to 100 km log-pressure altitude. `SPLIT_KERNEL`
takes precedence over the other vertical settings and samples altitude
according to the supplied kernel.

When `m` is configured, each child receives the selected total mass
divided by the number of children, with an optional uniform perturbation.
For total mass $M$, child count $N$ and perturbation width $U$ (set by
`SPLIT_UM`), the child mass is

$
m_i = \frac{M + U(r_i - 0.5)}{N},
$

where each $r_i$ is independently sampled uniformly between zero and one. `SPLIT_UM` is an absolute uniform perturbation, not a relative or Gaussian uncertainty. At `SPLIT_UM = 0`, the selected total mass is preserved up to rounding; for positive `SPLIT_UM`, it is preserved only in expectation, and sufficiently large perturbations can produce negative child masses. The `idx` quantity, if configured, is reassigned sequentially from zero. Other configured quantities are copied from each selected parent; sums of other extensive quantities, such as accumulated mass-loss diagnostics, need not be preserved.

See [control parameters](../control-parameters.md) for command-line overrides.
