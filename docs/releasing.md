# Releasing bam2msa

This project uses GitHub Actions to build and test Linux and macOS binaries.
Windows native builds are not part of the current release workflow.

## CI matrix

| Platform | GitHub runner | Artifact |
|---|---|---|
| Linux x86_64 | `ubuntu-22.04` | `bam2msa-vX.Y.Z-linux-x86_64.tar.gz` |
| Linux aarch64 | `ubuntu-24.04-arm` | `bam2msa-vX.Y.Z-linux-aarch64.tar.gz` |
| macOS x86_64 | `macos-15-intel` | `bam2msa-vX.Y.Z-macos-x86_64.tar.gz` |
| macOS arm64 | `macos-15` | `bam2msa-vX.Y.Z-macos-arm64.tar.gz` |

Linux x86_64 and Linux aarch64 are built with `--static` for both `bam2msa`
and the Crystal TUI `bam2msa-tui`. macOS builds are normal dynamic binaries.
Every platform runs:

```bash
make spec
make positive
make msa-test
```

Linux x86_64 additionally runs `make release-check`, which includes the
per-case timing benchmark.

Release archives contain `bam2msa`, `bam2msa-tui`, `bam2msa_tui.py`, and
`README.md`. `samtools` is installed by CI but is not bundled in release
archives. macOS binaries are unsigned.

## CI trigger

The workflow runs only when a version tag matching `v*` is pushed. Pushing
ordinary commits to `master` does not trigger CI.

Open the **Actions** tab in GitHub and select **CI and draft release** to see
tag runs. A failed matrix job does not create a release.

## Release checklist

1. Update the CLI version in `src/bam2msa_cli.cr`.
2. Update `README.md` and `CHANGELOG.md`.
3. Run the local release check:

   ```bash
   make release-check
   ```

4. Commit and push the release changes to `master`.
5. Create and push an annotated tag:

   ```bash
   git tag -a vX.Y.Z -m "bam2msa vX.Y.Z"
   git push origin vX.Y.Z
   ```

6. Wait for all four matrix jobs to pass.
7. Open the draft GitHub Release and inspect the assets:

   ```text
   bam2msa-vX.Y.Z-linux-x86_64.tar.gz
   bam2msa-vX.Y.Z-linux-aarch64.tar.gz
   bam2msa-vX.Y.Z-macos-x86_64.tar.gz
   bam2msa-vX.Y.Z-macos-arm64.tar.gz
   SHA256SUMS
   ```

8. Download one or more assets and verify checksums:

   ```bash
   sha256sum -c SHA256SUMS
   ```

9. Publish the draft release manually.

The binary version is checked against the tag by every matrix job. A mismatch
fails the release before assets are packaged.

## Runner notes

- `ubuntu-24.04-arm` is a GitHub-hosted ARM64 runner for public repositories.
- `macos-15-intel` builds the Intel macOS artifact; `macos-15` builds arm64.
- GitHub may retire or rename runner labels. If a job cannot find a runner,
  update the matrix labels in `.github/workflows/ci.yml`.
- macOS users may need to remove the quarantine attribute before first launch:

  ```bash
  xattr -d com.apple.quarantine bam2msa
  ```

## What is not released

- Windows native binaries
- Bundled `samtools`
- Signed or notarized macOS binaries
- WASM/Web binaries

Windows users can use WSL and a Linux release in the meantime.

See `CHANGELOG.md` for version history.
