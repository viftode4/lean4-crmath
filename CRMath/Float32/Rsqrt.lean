/-
Copyright (c) 2022-2026 Alexei Sibidanov and Paul Zimmermann. Lean port (c) 2026 SLIME.
Released under the MIT license; see the file LICENSE-CORE-MATH.
-/
module

meta import Batteries.Util.HexFloat
public import CRMath.Util.Convert

/-!
# Correctly rounded `rsqrt` for `Float32`

Port of CORE-MATH's `cr_rsqrtf` (`src/binary32/rsqrt/rsqrtf.c`, commit 97a2730). Only
round-to-nearest-even is supported, and errno and exception flags are not modeled. Lean has no
signaling NaNs, and NaN results use the canonical quiet NaN `0x7fc00000`.
-/

open CRMath in
/-- `1 / √x`, correctly rounded to nearest even. Port of CORE-MATH's `cr_rsqrtf`. -/
@[expose] public def Float32.crRsqrt (x : Float32) : Float32 :=
  let u := x.toBits
  if u ≥ 0x7f800000 || u == 0 then
    if u <<< 1 == 0 then 1 / x -- ±0 gives ±∞
    else if u >>> 31 == 1 then -- negative: NaN for -∞ and below, NaN passthrough
      if (u &&& 0x7fffffff) > 0x7f800000 then x + x else Float32.ofBits 0x7fc00000
    else if u <<< 9 == 0 then 0 -- +∞ gives +0
    else x + x -- NaN
  else
    let xd := widen x
    let m := u <<< 8
    -- For three inputs, sqrt xd * (1 / xd) rounds one ulp too large under rounding up; C
    -- multiplies by a correcting factor just below 1 for them.
    let c :=
      if u == 0x2f7e2a || m == 0xbdf8a800 || m == 0x55b7bd00 then hexf!"0x1.ffffffffffffep-1"
      else 1.0
    narrow (xd.sqrt * (c / xd))
