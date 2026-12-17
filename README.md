# MD analysis codes: antifreeze protein / ice–water interface

C++ post-processing codes for GROMACS molecular dynamics simulations of a
type III antifreeze protein (AFP) at an ice–water interface. They cover the
wild-type protein and the T18N mutant (residue 18 Thr → Asn), with five-site
water (TIP5P-type: each water takes 5 lines in the `.gro` file).

**Input data is not included.** This folder contains source code only. The
`.gro`, `.xvg` and `.dat` files each code reads must be supplied from your own
simulations, using the names described below.

---

## General notes (apply to every code)

- **No command-line arguments.** Every setting is hard-coded near the top of
  `main()`: input file prefixes, number of frames, atom counts, cutoffs and
  residue names. Edit these for each system before compiling.
- **Compile:** `g++ -O2 -o program program.cpp`. Every file in this folder
  compiles with g++ (C++11).
- **`.gro` parsing:** after atom number 9999 the atom-name and atom-number
  columns run together. The codes handle this with a hard-coded index switch,
  e.g. `if(i<10000)`, which must match your system size.
- **Protein first, water after:** the codes assume the `.gro` file lists the
  protein atoms first (998 atoms for wild-type, 1002 for T18N; 1231 in one
  other system) and then water at 5 sites per molecule.
- **Ice-binding site (IBS) residues** used throughout:
  9GLN, 12PRO, 13ILE, 14ASN, 15THR, 16ALA, 18THR (18ASN in the mutant),
  19LEU, 20VAL, 21MET, 41VAL, 42SER, 44GLN, 61LYS.
  Any other protein atom counts as non-IBS.

### Typical pipeline

```
conf_N.gro ──► q6bar ──► q6b_N ──► icemolecules_batch ──► icemolecules_N.dat
                                                       └► watermolecules_N.dat
                                                                 │
conf_N.gro ─────────────────────────────────────────────────────► hbond_analysis
```

⚠ The output name of `q6bar.cpp` (`q6b_N`) must match the input name in
`icemolecules_batch.cpp` (`q6b_ncon_1ns_N`). Change one of them.

---

## 1_order_parameters

### `q6bar.cpp`

Computes the **locally averaged Steinhardt bond-order parameter q̄6**
(Lechner–Dellago) for every water oxygen. It uses spherical harmonics Y₆ₘ
over neighbours within `rcut = 0.35 nm` and applies periodic boundaries.

- **Input:** `conf_1.gro … conf_1000.gro`
- **Settings:** `number_of_files`, `protein_atoms`, `rcut`, `basename`
- **Output:** `q6b_N`, one line per water with these columns:
  serial, residue number, atom number, **q̄6**, `ncon`, number of neighbours.
  `ncon` counts the neighbours with q6ᵢⱼ ≥ 0.2 ("ice-like bonds").

### `tetorder.cpp`

Computes a **distance-based tetrahedral order parameter** for every water
oxygen. It takes the 4 nearest neighbours within `rcut = 0.53 nm` and uses the
spread of the six edge lengths of the tetrahedron they form:
`T = 6·Σᵢ≠ⱼ(lᵢ−lⱼ)² / (15·Σ lᵢ²)`. That value is then averaged over the
molecule and its neighbours.

- **Input:** `mut0.gro … mut199.gro`. It is set up for the mutant
  (`protein_atoms = 1002`).
- **Output:** `li_1ns_N`, with columns serial, residue number, atom number and
  averaged tetrahedrality. It also reports molecules that have fewer than 4
  neighbours.

---

## 2_ice_identification

### `icemolecules_batch.cpp`

Classifies each water molecule as **ice-like (q̄6 ≥ 0.4)** or **liquid**,
frame by frame.

- **Input:** the `q6bar` output files `q6b_ncon_1ns_0 … q6b_ncon_1ns_10`
- **Output:** `icemolecules_N.dat` and `watermolecules_N.dat`. Each line holds
  the 5 atom indices of one water molecule, so they can be used as index
  groups or as input to `hbond_analysis`.

### `icemolecules_interface.cpp`

Single-frame version. It keeps only ice-like molecules (q̄6 ≥ 0.4) whose
**x-coordinate lies below a hand-set interface position** (`6.76 + 0.5 nm` as
set), meaning ice next to the ice–water interface.

- **Input:** `q6b_0` and `conf_0.gro`
- **Output:** `icemolecules_0.dat`, with 3 atom indices per molecule
- **Note:** the interface cutoff is set by hand for each snapshot; adjust it
  to where the interface lies in your frame.

---

## 3_hydrogen_bonds

### `hbond_analysis_WT.cpp` and `hbond_analysis_T18N.cpp`

Counts **hydrogen bonds between the protein and its surroundings**, split four
ways:

| Output file | Pair |
|---|---|
| `hbond_iceIBS_N.dat` | ice ↔ IBS |
| `hbond_icenonIBS_N.dat` | ice ↔ non-IBS |
| `hbond_waterIBS_N.dat` | liquid water ↔ IBS |
| `hbond_waternonIBS_N.dat` | liquid water ↔ non-IBS |

- **H-bond criterion:** donor–acceptor distance ≤ 0.35 nm and
  donor–H···acceptor angle ≥ 150°. Both directions are counted, with protein
  and water each acting as donor.
- **Input:** `conf_272_N.gro`, `icemolecules_N.dat` and `watermolecules_N.dat`
  for N = 0…10
- **Output:** each file lists donor, H, acceptor and the residue/atom involved,
  followed by a line with the total.
- **WT vs T18N:** residue `18THR` or `18ASN`, 51,369 or 51,373 atoms, and the
  matching loop bounds.

---

## 4_OOO_angles

### `OOO_calculations_mutant.cpp`

Computes **O–O–O triplet angles of hydration water** around the protein:

1. Selects water oxygens within 0.45 nm of the IBS heavy atoms (IBS hydration
   shell) and within 0.30 nm of the non-IBS heavy atoms (non-IBS shell).
2. For each selected oxygen, finds the oxygens within 0.35 nm and writes every
   O–O–O angle it forms with them.

- **Input:** `conf_0.gro … conf_10000.gro` (T18N, 31,002 atoms)
- **Output:** `IBS_N.xvg` and `nonIBS_N.xvg`, one angle (in degrees) per line

### `OOO_calculations.cpp`

The wild-type version: single input file `runout8.gro`, 30,998 atoms,
residue `18THR`. It writes `IBS.xvg` and `nonIBS.xvg`.
⚠ `number_of_files = 0` and the loop starts at 1, so **as written it processes
nothing**. Set `number_of_files = 1` before running it.

### `OOO_calculations_plane.cpp`

Computes O–O–O angles for **liquid water near the ice surface**, with no
protein involved. It selects water oxygens with x < 3.6 nm or x > 5.67 nm,
i.e. outside the ice slab, then computes angles with neighbours within
0.35 nm.

- **Input:** `conf_100.gro`
- **Output:** `surface_water_1.xvg`

### `gen_histogrambins_OOO.cpp`

Builds the **O–O–O angle distribution**: a histogram with 50 bins from 0 to
180°, averaged over all frames.

- **Input:** `IBS_0.xvg … IBS_5000.xvg`, from `OOO_calculations_mutant`
- **Output:** `OOO_IBS.xvg`, with columns bin centre and average count per frame
- To get the non-IBS distribution, change `basename` to `nonIBS_`.

---

## 5_protein_orientation

### `check_orientationangle.cpp`

Computes the **orientation angle of the protein** over time. It reads the
centre-of-mass trajectories of three residue groups (Q, N, V), builds the
plane through them, takes the plane normal, and reports its angle to the
x-axis (the ice-surface normal), shifted by −90°.

- **Input:** `comQ.1.7.xvg`, `comN.1.7.xvg` and `comV.1.7.xvg`, e.g. from
  `gmx traj -com`. Each has 25 header lines and 50,001 frames.
- **Output:** `angledist1.7.50.xvg`, with columns frame and angle (°)

### `histograms_orientationangle.cpp`

Builds **histograms of the orientation angle** for 40 runs, named
`angledist0.7…1.675.50.xvg` in steps of 0.025. It uses only frames
30,001–50,000, i.e. the equilibrated part.

- **Output:** `angle<X>.50.xvg` (the trimmed time series) and `bin<X>.50.xvg`
  (a 20-bin histogram spanning min−3° to max+3°)

### `auto-correlation_orientationangle.cpp`

Computes the **time autocorrelation of the orientation angle**,
Σ θ(t)·θ(t+τ), for the same 40 `angledist*.xvg` files.

- **Output:** `timecorrelation<X>.50.xvg`, with columns lag τ (frames) and
  correlation
- ⚠ The result is **not normalised**. The triple loop is also extremely slow
  (on the order of 10¹³ operations per file), so it is not practical on 50,001
  frames as written. Rewrite it as a single loop over t for each lag, or use an
  FFT.

---

## 6_escape_and_displacement

These codes analyse pulling or escape runs, in which the protein moves away
from the ice surface along x.

### `average_escape.cpp`

Computes the **average displacement curve**. It averages the x-coordinate
over 40 independent runs (`1.xvg … 40.xvg`, 17 header lines skipped, 5,001
frames each) and subtracts a reference starting position of 0.8 nm.

- **Output:** `avg_displacement.txt`, one value per frame

### `escape_curveplot.cpp`

Computes the **mean first-passage time against distance**. For 20 runs
(`distall_1.xvg … distall_20.xvg`), it records the first time the x-distance
reaches each of 21 thresholds from 0.825 to 3.5 nm, then averages over runs.

- **Output:** `x_coord_N.xvg` (time vs x-distance) and, on screen, the average
  time per threshold
- ⚠ A threshold counts as reached only if the distance falls within ±0.001 nm
  of it. Crossings between frames can be missed, and a threshold that no run
  reaches causes a division by zero.

### `coord_probdist.cpp`

Extracts the time and x columns from `coord_lj.xvg` (100,001 lines) into
`xdata.xvg`. Despite its name it does not compute a distribution itself; use
`gen_histogrambins` on its output for that.

### `gen_histogrambins.cpp`

Builds a **probability distribution of a distance**: a 20-bin histogram of the
second column of `1.7(2).xvg` (3,000 frames), spanning min−0.05 to max+0.05.

- **Output:** `bin1.7(2).data`, with columns bin centre and count

---

## 7_setup_checks

These check the system during setup. They are not property calculations.

### `chk_COM_position.cpp`
Prints the **mass-weighted centre of mass of the IBS residues** from
`emoutwhole.gro` (50,638 atoms), using masses of H, C, N and O only.

### `chk_molecules_overlap.cpp`
Finds **overlapping water molecules** after energy minimisation: water oxygen
pairs closer than 0.1 nm in `emwaterout.gro` (13,440 atoms). It prints the
offending pairs and the total, and writes the parsed coordinates to
`data.txt`.

### `surface_molecules.cpp`

Identifies **ice-surface molecules**: the water oxygens within 0.1 nm of the
largest x-coordinate in the ice slab, read from `em_outwhole.gro`. Ice
coordinates start after line 37,928.

- **Output:** `surfacemol.txt`, a GROMACS index group `[icesurface]`, and
  `icedata.txt`, a dump of the parsed ice atoms

---

## alternates

### `average_escape_offset_2.0.cpp`
Identical to `average_escape.cpp` except that it subtracts a reference
position of **2.0 nm** instead of 0.8 nm. Use it for a system that starts
further from the surface.
