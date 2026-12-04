# F_e(3,3;4) <= 754 — reproducibility package

Author: Claudio Mattioni. Date: 4 December 2026.

This package re-runs, on any computer with a Java Development Kit, the exact verification behind the bound F_e(3,3;4) <= 754. The mathematics is in `paper/`.

## What is verified

1. G = Cay(Z_763, S), |S| = 148, is K4-free (exhaustive exact check).
2. For the certificate (edge weights gamma, triangle weights w, number lambda), every Fourier block B_j - lambda*I is positive definite, by exact fraction-free elimination over the Gaussian integers, and sum(gamma) - N*lambda < 2*sum(w). This gives F_e(3,3;4) <= 763.
3. After deleting 9 vertices the same inequality holds for the induced subgraph, in exact rational arithmetic. This gives F_e(3,3;4) <= 754.

No floating-point result is trusted: floating-point numbers appear in the logs for information only.

## Requirements

- JDK 21 (tested with Eclipse Temurin 21.0.13 on Windows 11; the `.sh` scripts were run under Git Bash). No other software or library.
- 4 GB of free memory. The verifier uses at most 4 threads.

## Quick check (a few minutes)

- Linux, macOS, Git Bash: `sh run_verify.sh`
- Windows: double-click `run_verify.bat`, or run `.\run_verify.bat` in a terminal

The script compiles the verifier into `out/` and checks one block per symmetry orbit (40 blocks). Expected last line:

    CERTIFICATE VALID: F_e(3,3;4) <= 754 (induced subgraph, deleted = [0, 2, 4, 243, 245, 281, 486, 522, 524])

The exit code is 0 when the certificate is valid.

## Full check (about 11 minutes on the test machine)

`sh run_verify_all_blocks.sh` or `.\run_verify_all_blocks.bat` checks all 382 blocks j = 0..381 without using the multiplier symmetry. Expected: `C3 summary: 382/382 blocks PASS` and the same last line.

## Reference logs

`expected_output/verify_754.log` (quick check) and `expected_output/verify_754_all_blocks.log` (full check) were produced by the two scripts from this package. Only their `certificate:` line was edited, to show the path relative to the package. Timings in the logs depend on the machine.

## Other commands (after one of the scripts has compiled the verifier)

| Command | Purpose |
|---|---|
| `java -cp out SelfTest` | unit tests: minors, trigonometric enclosures, block formula against full spectra |
| `java -Xmx4g -cp out Verify certificates/cert_Z763_deg146.txt` | earlier certificate, bound 763 |
| `java -cp out ChooseDeletion certificates/cert_Z763_deg148.txt` | heuristic choice of deletable vertices (not part of the proof) |

`Verify <certificate> [--all-blocks] [--threads k] [--delete v1,v2,...]`, with k <= 4.

## Contents

| Path | Content |
|---|---|
| `paper/` | manuscript (PDF and DOCX) |
| `certificates/cert_Z763_deg148.txt` | certificate used for the bound 754 |
| `certificates/deleted_vertices.txt` | the 9 deleted vertices |
| `certificates/cert_Z763_deg146.txt` | earlier certificate (bound 763) |
| `verifier/src/` | exact verifier, Java, BigInteger and BigDecimal only |
| `expected_output/` | reference logs |
| `LICENSE` | MIT licence for the source code and scripts |

The programs used to search for the graph and the weights are not included. They are heuristic and nothing in the proof depends on them.

## Certificate file format

Plain text, one item per line:

- `n 763` : the group Z_n.
- `S ...` : the connection set.
- `gen 8 762` : multipliers; weights are extended to all classes by x -> u*x.
- `lambda ...` : the rational number lambda.
- `gamma s value` : weight of the edge class of difference s.
- `w a b value` : weight of the translation class of the triangle {0, a, a+b}.

## Licence

- Source code and scripts (`verifier/`, `run_*.sh`, `run_*.bat`): MIT licence, see `LICENSE`.
- Paper, certificates and logs (`paper/`, `certificates/`, `expected_output/`): Creative Commons Attribution 4.0 International (CC BY 4.0), https://creativecommons.org/licenses/by/4.0/

Copyright (c) 2026 Claudio Mattioni.
