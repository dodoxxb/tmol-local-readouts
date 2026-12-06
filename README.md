<div align="center">

# Tracing local electrostatic scores to individual atoms in tmol

**Zhicheng Du** · **Lan Ma**<sup>†</sup>  
Tsinghua Shenzhen International Graduate School, Tsinghua University · <sup>†</sup>Corresponding author

**English** · [简体中文](README.zh-CN.md) · [Reproduction guide](docs/REPRODUCTION.md) · [BSD-3-Clause](LICENSE)

*When two residues exchange rank, which atom accounts for the change?*

</div>

In oxymyoglobin, Lys96 ranks ahead of Phe138 by heme electrostatic interaction magnitude in the deposited 1MBO model. Re-refinement reverses that order. The block-pair scores show the reversal. Tracing the individual heme atoms reveals that **O1A contributes +0.147 of the +0.153 change** in the signed Lys96 score. [Values for both models](evidence/1mbo-refinement.json)

<p align="center"><img src="docs/assets/1mbo.png" width="720" alt="Myoglobin and its heme, followed by the Lys96 and Phe138 rank reversal and the O1A contribution to the signed Lys96 score change."></p>

This independent extension of tmol reads the interaction of a named atom with a partner block, tests whether the existing block sum determines it, and evaluates eligible terms and their weighted coordinate derivatives on CPU or CUDA. It uses the unweighted off-diagonal electrostatic term on a fixed prepared structure. [Upstream tmol](https://github.com/RosettaCommons/tmol)

## Try one score

From the repository root, run this with Python 3.10 or later. The example uses the standard library and runs offline.

```bash
python3 tools/issue_report.py check examples/1MBN-O1D-A45.json
```

This second myoglobin case asks for heme O1D against chain A Arg45. Look for `replay_passed: true` and a reference value near **−1.623126**. The JSON records the coordinates, charges, target atoms and gradient weights for that question. You can also open `docs/index.html` directly in a browser, select **Replay in browser** and inspect or download the report. [Example input](examples/1MBN-O1D-A45.json)

## What survives aggregation?

| Reader's question | Observation | Evidence |
| --- | --- | --- |
| Can the net score of a block safely prune a top-five search? | It missed at least one true endpoint in **10/23** eligible original and reporter cases and **4/10** eligible additional pigment cases. Bounding positive and negative contributions separately recovered all tested top-five sets. | [Per-case results, including exclusions](evidence/top5.csv) |
| Does a more detailed score better explain an experimental response? | In human CRABP2 (2FR3), electrostatic magnitude had Spearman **ρ = −0.09** with experimental shift changes across 15 matched residues. Proximity gave **ρ = 0.25** on the same residues. | [Residue-level shifts and predictors](evidence/2fr3-shifts.csv) |

Recompute these numbers and the opening figure's score changes with `python3 tools/check_evidence.py`. The [reproduction guide](docs/REPRODUCTION.md) also shows how to compare the search rules against exhaustive evaluation on all 34 saved inputs.

## Use it on your structure

| Task | Entry point |
| --- | --- |
| Name an atom in your mmCIF file and query a partner residue | [CPU/CUDA setup and worked example](docs/REPRODUCTION.md#read-a-new-structure) |
| Inspect the native score and derivative implementation | [CPU kernel](native/direct.cpp) · [CUDA kernel](native/direct.cu) · [Python interface](tools/direct_readout.py) |
| Revisit close scores in double precision | [Selective rank review](docs/REPRODUCTION.md#review-close-scores) |
| Send a discrepancy to a maintainer | [Issue template](.github/ISSUE_TEMPLATE/local-score.md) · [Replay or export a report](tools/issue_report.py) |
| Work on another backend | [Jittor and Kunpeng](ports/README.md) |

The v1.4.2 data attachment under GitHub Releases holds the structures, prepared snapshots and raw measurements for a larger replication. Its filename, size and SHA-256 are in the [asset manifest](evidence/archive.json). For attribution, see the [citation record](CITATION.cff) and [upstream credits](NOTICE.txt).
