# Reproducing a local score

## Start with an archived judgment

From the repository root:

```bash
python3 tools/issue_report.py check examples/1MBN-O1D-A45.json
python3 tools/check_evidence.py
```

The first command re-evaluates the score and weighted Cartesian derivative of one heme oxygen against Arg45. The stored reference is about −1.62312567; the originating float32 observation is about −1.62312615. The JSON output reports agreement and absolute errors separately. The second command rebuilds the front-page statistics from small per-case and per-residue records. Both commands work offline with Python 3.10+ and its standard library.

The [viewer](index.html) reads a local copy of the same example. Download the repository and open `docs/index.html` in a browser, or serve `/docs` with GitHub Pages. Opening an issue JSON in the viewer processes it on the device.

## Read a new structure

For a fresh mmCIF query use Linux, NumPy, PyTorch, a C++17 compiler and a tmol source install with its extern headers and ligand dependencies. CUDA additionally needs a matching NVIDIA-enabled PyTorch and nvcc. The archived native environment used Python 3.12, torch 2.15.0, NumPy 2.5.5, Biotite 2.0.0 and AtomWorks 3.1.0. These are the versions used to prepare the study structures.

For source parity, clone upstream alongside this repository. In the commands below, start at the root of this repository in an environment with PyTorch for your device. Set the environment's bin directory on PATH.

```bash
patch_file="$PWD/native/tmol-audited-runtime.patch"
git clone https://github.com/RosettaCommons/tmol.git ../tmol-upstream
git -C ../tmol-upstream checkout 9997b06539d210322b00b1b8cd11e676c1793ace
git -C ../tmol-upstream apply "$patch_file"
python -m pip install "scikit-build-core>=0.10" "cmake>=3.24,<4" "pybind11>=2.12" ninja packaging
python -m pip install --no-build-isolation -e '../tmol-upstream[ligand]'
export TMOL_USE_JIT=1
python tools/build_native.py --out build
```

The measured tmol checkout was `07a0d1c4b55359467fbd0c83727776bb73c60ad3`. The patch carries the changes relative to the public base. [Upstream base](https://github.com/RosettaCommons/tmol/tree/9997b06539d210322b00b1b8cd11e676c1793ace)

For example, use the archived `data/structures/1MBN.cif` from the companion asset, or supply your own coordinate file. Here `HEM` is the deposited component, `O1D` is its atom, and `A 45` identifies the partner residue.

```bash
python tools/inspect_endpoints.py data/structures/1MBN.cif HEM O1D A 45 --lib build
```

On the archived file this reports 43 matched heavy atoms, 12 source atoms contributing to the block pair, and an O1D score near −1.623126. If several deposited occurrences match, the output lists their keys. Pass the desired five-field key with `--component-key` (for this example, `'["A",155,"","HEM","C"]'`). Partial mappings, ambiguous partners and queries outside the validated support carry an explicit status. Rebuild the input when preparation, coordinates or eligible pairs change.

For CUDA, build with `python tools/build_native.py --cuda --out build` and add `--device cuda:0` to either the structure reader or the issue replay. Builds use the visible GPU architecture by default. The structure reader includes file preparation; a replay starts with those choices already fixed.

## Repeat the larger panel

The **v1.4.2 Release asset** is named `tmol-local-readouts-evidence-v1.4.2.zip`. Its byte count and SHA-256 are in the [asset manifest](../evidence/archive.json). Check the archive against that digest. Extract it in a separate directory; it contains its own `README.md` and `SHA256SUMS`. The examples in this guide use `data/` to mean its extracted data directory; substitute its actual path when invoking the tools.

```bash
python tools/check_evidence.py --snapshots ../tmol-evidence/data
```

This path requires NumPy. It recomputes the search bounds for every eligible endpoint, orders the exhaustive scores, and compares each case with its saved top-five outcome. There are 20 original, four reporter and ten pigment snapshots. One original component has three endpoints; it contributes a valid snapshot and has no top-five comparison. The [roster](../evidence/top5.csv) also retains requests with an absent target or other exclusion. Empty count fields denote an inapplicable comparison. A positive miss count is the number of endpoints missed in that case.

To inspect the work done by each search rule for an individual case, run `python tools/screen.py ../tmol-evidence/data/endpoint-replay/13DZ-NAP.npz`. The output includes the rows and atom pairs visited and the number of missed endpoints for each k. With elementary scores of both signs, the absolute net cell score can underestimate an individual endpoint. The larger of the positive mass and absolute negative mass bounds the endpoint magnitude. Constructing those masses also has a cost.

## Review close scores

[Selective review](../tools/rank_capsule.py) takes an archived snapshot and a calibrated error radius in score units. It recomputes in FP64 the rows whose magnitude gaps could change a comparison under that radius. The bound is conditional on the radius supplied for the device and preparation. Use `--full` for an exhaustive FP64 control. The following illustrative radius can be replaced with a calibration for your environment.

```bash
python tools/rank_capsule.py ../tmol-evidence/data/endpoint-replay/1MBN-HEM.npz --lib build --radius 0.00001 --out ranks.json
```

To attach a single result to an issue, use `tools/issue_report.py export` on a fixed-input snapshot and choose a score row or a gradient atom. Pass the original observation with `--observation` when investigating a discrepancy that could disappear during reduction. The [issue template](../.github/ISSUE_TEMPLATE/local-score.md) asks for the expected and observed result.

## Sources and interpretation

- The 1MBO figure compares the deposited model with its PDB-REDO re-refinement. Panel c shows interaction magnitudes; panel d reports signed differences (re-refined minus deposited). The models and their digest-identified score records cover the same named heme occurrence. [PDB 1MBO](https://www.rcsb.org/structure/1MBO) · [PDB-REDO 1mbo](https://pdb-redo.eu/db/1mbo) · [Score records](../evidence/1mbo-refinement.json)
- The quickstart uses a separate structure, 1MBN. Its reduced JSON carries the deposited-file digest, prepared atom indices, charges, pairs and reference answers. [PDB 1MBN](https://www.rcsb.org/structure/1MBN)
- For 2FR3, compute the shift change as the Euclidean magnitude of ΔH and 0.154 × ΔN on residues with both free and bound assignments and a score. The geometric predictor is the negative minimum heavy-atom distance. Average ranks handle ties. The correlations describe one protein–ligand system. [PDB 2FR3](https://www.rcsb.org/structure/2FR3) · [BMRB 27945](https://bmrb.io/data_library/summary/index.php?bmrbId=27945) · [BMRB 27946](https://bmrb.io/data_library/summary/index.php?bmrbId=27946)
- Local CPU and GPU checks were run by the development team. A blinded replay by a researcher in another laboratory remains future work. For platform-specific status, see the [optional backends](../ports/README.md).
