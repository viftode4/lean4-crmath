# CRMath

Correctly rounded elementary functions for Lean's `Float` and `Float32`, in pure Lean.

Lean core's `Float.exp`, `Float.sin`, and so on call the platform's C math library. Their results
depend on the platform, they are not correctly rounded (glibc misrounds all of them on some
inputs), and they don't reduce in the kernel. The functions in this library are ports of the
[CORE-MATH](https://core-math.gitlabpages.inria.fr/) project's correctly rounded C code. They are
written using only the IEEE operations that core models (`+ - * /`, `sqrt`, `fma`, bit
conversions, and the `Float32` ↔ `Float` conversions; see [Performance](#performance)), so they

- always return the correctly rounded result (round to nearest, ties to even);
- give the same result on every platform, compiled or in `#eval`;
- reduce in the kernel, so `decide +kernel` can prove facts about specific values.

Each function is named after the C function with a `cr` prefix: `x.crExpm1` computes `exp x - 1`.
NaN results are Lean's canonical NaN. Lean has no signaling NaNs, so a function that treats them
specially in C (`hypot ±∞ sNaN` is NaN there) sees a quiet NaN here.

| Function | `Float` | `Float32` |
|---|---|---|
| `crExpm1` | ✓ | ✓ |
| `crLog1p` | ✓ | ✓ |
| `crHypot` | ✓ | ✓ |
| `crExp`, `crExp2` | ✓ | ✓ |
| `crLog`, `crLog2`, `crLog10` | ✓ | ✓ |
| `crCbrt` | ✓ | ✓ |
| `crSinh`, `crCosh`, `crTanh` | ✓ | ✓ |
| `crAsinh`, `crAcosh`, `crAtanh` | ✓ | ✓ |
| `crAsin`, `crAcos`, `crAtan` | ✓ | ✓ |
| `crAtan2` | ✓ | ✓ |
| `crSin`, `crCos`, `crTan` | ✓ | ✓ |
| `crPow` | ✓ | ✓ |
| `crRsqrt` | | ✓ |

These are the 20 functions that core has for each type, plus `crExpm1`, `crLog1p` and `crHypot`, and
`crRsqrt` for `Float32` only (CORE-MATH has no `binary64` version): 47 of CORE-MATH's 83 `binary32`
and `binary64` functions. Ports of the others (`exp10`, `exp2m1`, `log2p1`, `sinpi`, `erf`,
`lgamma`, `tgamma` and so on) are listed in
[issue #16](https://github.com/fgdorais/lean4-crmath/issues/16).

This is a cell of the Batteries Cell Network: it is kept compatible with
[Batteries](https://github.com/leanprover-community/batteries) and the other cells.

## Usage

```toml
[[require]]
name = "crmath"
git = "https://github.com/fgdorais/lean4-crmath"
rev = "main"
```

```lean
import CRMath

#eval (1.0 : Float).crExpm1 -- 1.718282

example : (Float.crExpm1 1.0).toBits = 0x3FFB7E151628AED3 := by decide +kernel
```

`import CRMath` brings in both types. To import only one of them, use `import CRMath.Float` or
`import CRMath.Float32`; to import a single function, use its module, such as
`import CRMath.Float.Expm1`.

## API

The API is the `Float.cr*` and `Float32.cr*` functions listed above. Their arguments follow the C
functions: `crAtan2 y x` is the argument of `x + i y`, `crPow x y` is `x ^ y`, and the trigonometric
functions work in radians.

Special values (infinities, signed zeros, NaN, and arguments outside the domain) are those of C99
Annex F, as in CORE-MATH: for example `crLog` is `-∞` at `±0` and NaN on negative numbers, and
`crPow x 0 = 1` even for a NaN `x`. Each function's docstring lists its notable special values.

The ports' tables and helpers live in the `CRMath` namespace (for example `CRMath.Exp` and
`CRMath.Expf` for `crExp` on `Float` and `Float32`). They are public only so that the kernel can
unfold the functions, and they may change in any release.

## Performance

`crmath-check bench N` times each function on `N` pseudo-random inputs, and `native/bench.c`
(`make -C native bench`) times CORE-MATH's C code on the same inputs. `scripts/bench.sh` runs both
and writes [BENCHMARKS.md](BENCHMARKS.md). On an x86-64 cloud machine, the `Float32` functions take
1.3 to 2.7 times as long as the C code and the `Float` functions mostly 1.5 to 4 times as long;
`Float` `sin`, `cos` and `tan` are slower.

The `Float32` functions compute in `Float`. The conversions `CRMath.widen` and `CRMath.narrow` have
the bit-level conversions `Float32.toFloatExact` and `Float.toFloat32RN` of Batteries as logical
models, which unfold in the kernel, but compile to core's `Float32.toFloat` and `Float.toFloat32`,
which are C casts and several times faster. The two agree on every input (`scripts/check.sh` checks
this): they differ only in the payload of a NaN result, which `toBits` does not expose.

## Testing

Each port is checked bit for bit against CORE-MATH's C code, which is vendored unmodified in
`native/core-math` for this purpose only:

- unary `Float32` functions on all 2^32 inputs;
- `Float` functions on CORE-MATH's list of hard-to-round inputs plus millions of random inputs;
- binary `Float32` functions on CORE-MATH's hard-to-round inputs (where listed) plus millions of
  random inputs.

Each port is also checked against test vectors computed independently of CORE-MATH's code, with
mpmath at 1200 and 1600 bits and exact rounding (`test/vectors`, made by `test/vectors/gen.py`, and
`gen-expm1.py` for `expm1`): 9,000 to 12,500 cases per function (both types together), made of
special values and their neighbors, a sample of CORE-MATH's hard-to-round inputs, and random inputs.

The test library `CRMathTest`, built by CI, runs a sample of these cases (generated by
`scripts/gen_tests.py`) and a few kernel reductions. It also checks special values (infinities,
signed zeros, NaN and domain boundaries) by kernel reduction, and checks on all sampled inputs that
the ports of odd and even functions are odd and even and that `crHypot` and `crAtan2` have their
symmetries.

The comparison with the C code takes a few minutes and needs a C compiler and Python. The check
against the test vectors takes a few seconds and needs neither:

```sh
scripts/check.sh            # all functions, C code and test vectors
scripts/check.sh log1p      # one function
scripts/check_vectors.sh    # test vectors only
```

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for how the ports are written and checked, and for the
steps to add a function. Open tasks are listed in
[issue #16](https://github.com/fgdorais/lean4-crmath/issues/16). Before you start on one, please
comment there with what you plan to do and when you expect to finish.

## License

The Lean ports are derived from CORE-MATH and keep its MIT license and copyright notices; see
`LICENSE-CORE-MATH`. Everything else is under the Apache 2.0 license in `LICENSE`.
