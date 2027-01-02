# Changelog

All notable changes to `light-curve-dmdt` library crate will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

--

### Changed

--

### Deprecated

--

### Removed

--

### Fixed

--

### Security

--

## [0.10.0] 2027-01-02

### Added

- Bayesian blocks algorithm for automatic dm-dt grid boundary selection
  (Scargle et al. 2013), repeated values are counted together, as in astropy
  https://github.com/light-curve/light-curve-dmdt/issues/1
  https://github.com/light-curve/light-curve-dmdt/pull/104 https://github.com/light-curve/light-curve-dmdt/pull/127
  - New module `bayesian_blocks` with `BayesianBlocks` struct and convenience functions
  - `DmDt::from_auto_dt_linear_dm()` for automatic dt grid with linear dm grid
  - `DmDt::from_auto_grids()` for automatic boundaries on both axes

### Changed

- **Build breaking** bump minimum supported Rust version to 1.98 https://github.com/light-curve/light-curve-dmdt/pull/127
- **Breaking** new `fast-math` Cargo feature, enabled by default, uses "algebraic" floating-point
  operators via the `reassoc` crate, so results may differ in the last digits
  https://github.com/light-curve/light-curve-dmdt/pull/127
- `DmDt::gausses()` and `DmDt::cond_prob()` are faster, they call `ErrorFunction::erf()` directly
  instead of `ErrorFunction::normal_cdf()` https://github.com/light-curve/light-curve-dmdt/pull/127
- **Breaking** `ErfFloat` trait requires `num_traits::AsPrimitive<usize>`
  https://github.com/light-curve/light-curve-dmdt/pull/127
- `DmDt::points()` and `DmDt::dt_points()` are faster, they walk through dt grid borders instead of
  calling `GridTrait::idx()` for each pair https://github.com/light-curve/light-curve-dmdt/pull/127

## [0.9.0] 2025-12-02

### Changed

- **Build breaking** bump minimum supported Rust version to 1.85 https://github.com/light-curve/light-curve-dmdt/pull/93
- Update Rust edition to 2024 https://github.com/light-curve/light-curve-dmdt/pull/93
- Update `png` to 0.18 https://github.com/light-curve/light-curve-dmdt/pull/93
- **Breaking** update `ndarray` to 0.17, change public
  interfaces: https://github.com/light-curve/light-curve-dmdt/pull/96
    - `GridTrait::get_borders()` now returns `ArrayView1<'_, T>` instead of `&Array1<T>`
    - `to_png()` now takes `&ArrayRef2<u8>` instead of `&Array2<u8>`

## [0.8.0] 2024-12-04

### Changed

- **Breaking** update `ndarray` to 0.16, it is breaking because we publicly re-export it
- **Breaking** minimum supported Rust version is set to 1.67

## [0.7.1] 2022-12-30

### Added

- Explicitly set the minimum supported Rust version to 1.60

## [0.7.0] 2022-12-30

### Added

- `serde` non-default Cargo feature for `DmDt` (de)serialization, brings optional `serde` v1 crate and turns on
  `ndarray/serde` feature https://github.com/light-curve/light-curve-dmdt/pull/18

### Changed

- **breaking** `to_png()` function and `png` crate re-export are now under non-default `png` Cargo feature
- **Braking** `Grid` trait is renamed to `GridTrait`, while `Grid` enum is introduced to handle all grid
  variants https://github.com/light-curve/light-curve-dmdt/pull/17

## [0.6.1] 2022-12-28

### Fixed

- [docs.rs](https://docs.rs/light-curve-dmdt) build

## [0.6.0] 2022-11-30

### Added

- `light-curve-dmdt` publicly re-exports `ndarray` and `png` dependencies

### Changed

- **braking** The crate was split into two: the executable was moved into a separate crate `light-curve-dmdt-exec`
- The project repository was split from other 'light-curve*' crates and moved
  into <https://gituhb.com/light-curve/light-curve-dmdt>

## [0.5.0]

### Added

- README.md
- Documentation comments

### Changed

- Remove unused `Normalisable` trait
- Make `is_sorted()` private

## [0.4.0]

### Added

- This `CHANGELOG.md` file

### Changed

- `ndarray` is updated to 0.15.3, it is a breaking change

## [0.3.x]

—

## [0.2.x]

—

## [0.1.x]

—
