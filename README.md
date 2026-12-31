# before_gpv_attacks_simulations

2D simulations demonstrating key-recovery leakage in naive lattice-based signatures (GGH with Babai's round-off) and how randomized discrete Gaussian sampling (Klein's algorithm / GPV framework) mitigates it.

## Overview

This repository accompanies the blog post on the parallelepiped attack and the GPV framework. It compares:
- **Babai's Round-off (`sign_babai`)**: error vectors are distributed uniformly inside the fundamental parallelepiped of the secret basis, leaking the basis geometry.
- **Klein's Algorithm (`sign_klein`)**: randomized sampling from a discrete Gaussian over the lattice. With a sufficiently large smoothing parameter $s$, the resulting error cloud becomes isotropic and hides the secret basis.

## Project Structure

- `src/` — Rust implementation of the 2D lattice, Babai rounding, and Klein's discrete Gaussian sampler.
- `scripts/` — Python scripts for plotting the signature error clouds and fundamental parallelepiped.
- `Cargo.toml` / `Cargo.lock` — Rust dependencies and build configuration.
- `requirements.txt` — Python dependencies for visualization.

## Usage

1. Run the Rust simulation to generate signature samples:
   ```bash
   cargo run --release
   ```

2. Install Python dependencies and plot the results:
   ```bash
   pip install -r requirements.txt
   python scripts/plot_ggh_pk_leak.py
   ```

## References

- Nguyen & Regev (2006), *Learning a Parallelepiped: Cryptanalysis of GGH and NTRU Signatures*.
- Gentry, Peikert & Vaikuntanathan (2008), *Trapdoors for Hard Lattices and New Cryptographic Constructions*.
- Klein (2000), *Finding the Closest Lattice Vector When It's Unusually Close*.
