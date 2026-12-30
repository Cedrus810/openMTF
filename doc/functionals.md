# Exchange-correlation functionals

[中文](functionals.zh-CN.md)

openMTF evaluates exchange-correlation functionals with [libxc](https://libxc.gitlab.io) 7.0.0. It also has its own
implementation, which the program does not call; it is kept as a reserve and checked against libxc by the tests.

Functionals are used by the [user-defined functions](user-functions.md) 34, 60–62, 69, −69, 110, 1000, 1100–1102 (with
`special=1` also 63–65 and 111–113) and by the energy densities 4, 7, −7 of the energetic information project (menu 2000).

## Numbers

`--user-par xc=N` is `iDFTxcsel` of Multiwfn:

| `xc` | Functional | libxc |
|---|---|---|
| 0 | Slater exchange (LSDA) | `XC_LDA_X` |
| 1 | B88 exchange | `XC_GGA_X_B88` |
| 2 | PBE exchange | `XC_GGA_X_PBE` |
| 3 | PW91 exchange | `XC_GGA_X_PW91` |
| 30 | VWN5 correlation | `XC_LDA_C_VWN` |
| 31 | P86 correlation | `XC_GGA_C_P86` |
| 32 | LYP correlation | `XC_GGA_C_LYP` |
| 33 | PW91 correlation | `XC_GGA_C_PW91` |
| 34 | PBE correlation | `XC_GGA_C_PBE` |
| 70 | B97 (semilocal part, no exact exchange) | `XC_HYB_GGA_XC_B97` |
| 71 | HCTH/407 | `XC_GGA_XC_HCTH_407` |
| 80–85 | SVWN5 (0+30), BP86 (1+31), BLYP (1+32), BPW91 (1+33), PBE (2+34, default), PW91 (3+33) | sum of the two |

Total densities up to 1e-20 give 0, as in the original.

## Differences from the original Multiwfn

- **PW91 correlation (33, 83, 85):** libxc and the original differ. The denominator of the gradient coefficient C(r_s) of
  Rasolt and Geldart is 1 + 8.723 r_s + 0.472 r_s² + 0.07389 r_s³ in the original; the PW91 correlation of libxc 7.0.0 lacks
  the cubic term, which its own P86 has. With the term added the two are equal (`tests/test_dftxc.cpp`). At the test points of
  H2O and CH3 the energy densities differ by at most 2.5e-5 (relative), the potential of the PW91 correlation alone by 0.6 %
  in CH3, and the potentials of BPW91 and PW91 by 6e-5.
- **LDA potentials (0, 30, 80):** the original uses derivatives it never sets, and its values are wrong.
- The energy densities and closed-shell potentials of the other functionals agree in the 10 printed digits. The original
  differentiates open-shell potentials numerically; the relative differences are below 1e-8.

## openMTF's own implementation

| File | Content |
|---|---|
| `cpp/src/dftxc.hpp` | common interface |
| `cpp/src/dftxc_libxc.cpp` | `XcFunctional`: libxc, used by the program |
| `cpp/src/dftxc.cpp` | `own_xc_energy_density`, `own_xc_derivatives`: own code, reserve |
| `tests/test_dftxc.cpp` | comparison of the two |

- It covers all 17 numbers above and is written from the published formulas, not translated from the Fortran library of the
  original (whose license forbids changed sources).
- Each functional is one template function. With `double` it gives the energy; with the second-order automatic
  differentiation type `Jet` it gives all first and second derivatives with respect to
  (ρα, ρβ, \|∇ρα\|², \|∇ρβ\|², ∇ρα·∇ρβ), without hand-written derivatives.
- Formulas: VWN5 (Can. J. Phys. 58, 1200); B88 (PRA 38, 3098); P86 (PRB 33, 8822) with PZ81 (PRB 23, 5048); LYP (PRB 37,
  785); PW91 (PRB 46, 6671) with PW92 (PRB 45, 13244); PBE (PRL 77, 3865); B97 (JCP 107, 8554); HCTH/407 (JCP 114, 5497).
- Constants: PW91, B97 and HCTH use the rounded PW92 parameters of the paper, PBE the precise ones; the third opposite-spin
  coefficient of HCTH/407 is −19.2218, as in the original and in libxc.

**Accuracy** (measured 2026-12-29, 4000 random points per functional, ρ from 1e-6 to 1e2, closed-shell and polarized): except
for 33, 83 and 85, the energy density and the first and second derivatives differ from libxc by at most 1.6e-13 (relative). The
difference of 33, 83, 85 is the cubic term above, which the own implementation has, like the original.

**Possible uses:** reproducing the PW91 correlation of the original digit by digit; builds without libxc; checking new libxc
versions; a template for new functionals.

**Switching to it:** `cpp/src/userfunc.cpp` calls the functionals only in `xc_energy` and `xc_potential`. Replace
`s.xc->energy_density(x)` and `s.xc->derivatives(x)` by `own_xc_energy_density(u.xc, x)` and `own_xc_derivatives(u.xc, x)`;
arguments and results are the same.

**Adding a functional**

- From libxc: add a line to `functional_ids()` in `dftxc_libxc.cpp`. LDA and GGA are supported; a meta-GGA also needs the
  kinetic energy density, so `XcInput` would have to be extended.
- Own code: add `template <class T> T name(const Spins<T>&)`, the energy per volume, to `dftxc.cpp`, register it in
  `energy()`, and add its number to `tests/test_dftxc.cpp`.

## Citation and license

When a functional is used, cite libxc, S. Lehtola, C. Steigemann, M. J. T. Oliveira, M. A. L. Marques, SoftwareX 7, 1–5 (2018),
and the paper of the functional. libxc is licensed under MPL-2.0; openMTF links the unmodified release 7.0.0 statically, and
CMake downloads its source from the official libxc repository.
