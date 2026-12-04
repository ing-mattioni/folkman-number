# Repository Guidelines

## Project Structure

The Folkman reproducibility package is in `folkman-754/`. Run the commands below from that directory. The dependency-free Java verifier and its tests live in `verifier/src/`, with `Verify.java` as the verification entry point. The `certificates/` directory holds the degree-148 certificate and the nine-vertex deletion list for the bound of 754, plus the earlier degree-146 certificate for the bound of 763. See `paper/` for the manuscript and `expected_output/` for reference logs.

## Build and Verification

Use JDK 21 and allow 4 GB of free memory for certificate verification. Both runners compile the sources into `out/` before invoking the verifier.

- On Windows, run `.\run_verify.bat`. On Linux, macOS, or Git Bash, run `sh run_verify.sh`. The quick check verifies 40 symmetry representatives and should end with `CERTIFICATE VALID`.
- Run `.\run_verify_all_blocks.bat` on Windows or `sh run_verify_all_blocks.sh` in a POSIX shell to verify all 382 Fourier blocks. Expect `C3 summary: 382/382 blocks PASS` and the same validity result.

## Coding Style

Use four spaces for indentation. Keep Java classes in the default package, with PascalCase class names matching their filenames and lowerCamelCase method names. Preserve exact arithmetic in proof checks, using the existing rational and integer helpers. Keep floating-point calculations confined to diagnostics and test cross-checks. Keep the Windows and POSIX runners in sync when changing verifier arguments.

## Testing

Run `java -cp out SelfTest` after compilation and expect `SELFTEST: ALL PASS`. Add focused `test...` methods in `SelfTest.java` for arithmetic or block-computation regressions. Run the quick certificate check after verifier changes and the full check when touching block enumeration or symmetry reduction. Use the reference logs to compare results. Timings vary by machine.

## Commits and Pull Requests

Use a short, descriptive commit subject, such as `Check symmetry orbit representatives`. In the pull request, summarize the change, link any related issue, and report which verification commands passed. Explain how any certificate or deletion-list change affects the bound.
