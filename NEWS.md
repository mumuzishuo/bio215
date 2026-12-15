# METABRIC Explorer 1.0.0

The first integrated BIO215 release combines **metabricER 0.1.0**, **Shiny 0.2.1** and frozen model **metabric-er-enet-1.0.0**. The project version identifies a snapshot of the whole repository. The R package and app retain their own versions.

## Start here

- [Run the web app](https://mumu123.shinyapps.io/metabric-explorer/) or [download the local app](downloads/METABRIC_Explorer_v0.2.1.zip).
- [Install metabricER](metabricER/README.md), then use [the ten examples](downloads/example_input.csv) to check the [expected output](downloads/example_predictions.csv).
- [Download the pkgdown manual](downloads/metabricER_0.1.0_manual.zip). Extract the directory and open `index.html`. The reference pages and tutorials work offline.
- [Verify SHA-256 hashes](downloads/SHA256SUMS) and [review the validation steps](docs/VALIDATION.md).

## What changed

The integrated source supports installation from the repository root with `subdir = "metabricER"`. The training scripts now resolve paths under the checkout. Running the master script without arguments checks paths and syntax without fitting models. Recomputing precision–recall intervals from the same held-out scores aligns the bootstrap and point estimators. No patients were reassigned, no coefficients were changed and no threshold was retuned.

## Limits

The test set measures performance within METABRIC. Expression values were standardised upstream. This research and teaching software has no established diagnostic use. Repository downloads require access while the repository is private.
