import CRMath
import Batteries.Util.HexFloat

/-!
# `crmath-check`

Compares the ports with reference results. See `scripts/check.sh`.

* `crmath-check vec F FILE`: checks the `Float` function `F` on TestFloat-style lines `x y flags`
  (hexadecimal bit patterns; a binary function reads `x y z flags`).
* `crmath-check vec32 F FILE`: the same for `Float32`.
* `crmath-check bits F`: reads `Float` inputs (one or two hex bit patterns per line) from stdin
  and prints the results.
* `crmath-check hash32 F A B`: prints a hash of the `Float32` results for each block of `2 ^ 20`
  inputs with index in `[A, B)` (4096 blocks in all); `native/hash32.c` prints the same hashes.
* `crmath-check conv A B`: checks the compiled `Float32` ↔ `Float` conversions against their
  logical models near the `Float32` inputs in blocks `[A, B)` (see `hash32`; 4096 blocks in all).
* `crmath-check bench N [F...]`: times each function (or only the named ones, such as `f32.exp`)
  on `N` pseudo-random inputs and prints `F ns/call checksum`; `native/bench.c` does the same in C.
-/

/-- Unary `Float` functions by name. -/
def unary64 : List (String × (Float → Float)) :=
  [("expm1", Float.crExpm1), ("log1p", Float.crLog1p), ("cbrt", Float.crCbrt), ("exp", Float.crExp),
   ("exp2", Float.crExp2), ("log", Float.crLog), ("log2", Float.crLog2),
   ("log10", Float.crLog10), ("sinh", Float.crSinh),
   ("cosh", Float.crCosh), ("tanh", Float.crTanh),
   ("asinh", Float.crAsinh), ("acosh", Float.crAcosh),
   ("atanh", Float.crAtanh), ("asin", Float.crAsin), ("acos", Float.crAcos),
   ("atan", Float.crAtan),
   ("sin", Float.crSin), ("cos", Float.crCos), ("tan", Float.crTan)]

/-- Binary `Float` functions by name. -/
def binary64 : List (String × (Float → Float → Float)) :=
  [("hypot", Float.crHypot), ("atan2", Float.crAtan2), ("pow", Float.crPow)]

/-- Binary `Float32` functions by name. -/
def binary32 : List (String × (Float32 → Float32 → Float32)) :=
  [("hypot", Float32.crHypot), ("atan2", Float32.crAtan2), ("pow", Float32.crPow)]

/-- Unary `Float32` functions by name. -/
def unary32 : List (String × (Float32 → Float32)) :=
  [("expm1", Float32.crExpm1), ("log1p", Float32.crLog1p), ("cbrt", Float32.crCbrt),
   ("exp", Float32.crExp), ("exp2", Float32.crExp2), ("log", Float32.crLog),
   ("log2", Float32.crLog2), ("log10", Float32.crLog10), ("sinh", Float32.crSinh),
   ("cosh", Float32.crCosh), ("tanh", Float32.crTanh), ("asinh", Float32.crAsinh),
   ("acosh", Float32.crAcosh), ("atanh", Float32.crAtanh), ("asin", Float32.crAsin),
   ("acos", Float32.crAcos), ("atan", Float32.crAtan), ("sin", Float32.crSin),
   ("cos", Float32.crCos), ("tan", Float32.crTan), ("rsqrt", Float32.crRsqrt)]

def hexVal (s : String) : UInt64 :=
  s.foldl (init := 0) fun n c =>
    n * 16 + (if c.isDigit then c.toNat - 48 else c.toLower.toNat - 87).toUInt64

def hexN (w : Nat) (n : UInt64) : String :=
  let s := String.ofList (Nat.toDigits 16 n.toNat)
  String.ofList (List.replicate (w - s.length) '0') ++ s

def isNaN64 (b : UInt64) : Bool := b &&& 0x7fffffffffffffff > 0x7ff0000000000000
def isNaN32 (b : UInt64) : Bool := b &&& 0x7fffffff > 0x7f800000

def find {α} (fs : List (String × α)) (name : String) : IO α :=
  match fs.lookup name with
  | some f => pure f
  | none => throw <| .userError s!"unknown function {name}"

/-- Checks `f` on the lines of `path`; `f` maps the input fields to the result bits. -/
def vecWith (path : String) (arity : Nat) (isNaN : UInt64 → Bool) (w : Nat)
    (f : List UInt64 → UInt64) : IO UInt32 := do
  let mut bad := 0
  let mut n := 0
  for line in (← IO.FS.lines path) do
    let fields := (line.splitOn " ").filter (· ≠ "")
    if fields.length ≤ arity then continue
    n := n + 1
    let args := (fields.take arity).map hexVal
    let e := hexVal fields[arity]!
    let r := f args
    unless r == e || (isNaN r && isNaN e) do
      bad := bad + 1
      if bad ≤ 20 then IO.println s!"MISMATCH {line}: got {hexN w r}"
  IO.println s!"{n} cases, {bad} mismatches"
  return if bad == 0 then 0 else 1

partial def bits (f : List UInt64 → UInt64) : IO UInt32 := do
  let stdin ← IO.getStdin
  let stdout ← IO.getStdout
  let rec loop : IO Unit := do
    let line ← stdin.getLine
    if line.isEmpty then return
    let args := ((line.trimAscii.toString.splitOn " ").filter (· ≠ "")).map hexVal
    stdout.putStrLn (hexN 16 (f args))
    loop
  loop
  return 0

/-- Hash of the results of `f` on inputs `blk * 2 ^ 20 + i`; NaNs canonicalized. -/
def blockHash32 (f : Float32 → Float32) (blk : UInt32) : UInt64 := Id.run do
  let mut h : UInt64 := 0
  for i in [0:1 <<< 20] do
    let x := (blk <<< 20) + i.toUInt32
    let r := (f (Float32.ofBits x)).toBits
    let r := if r &&& 0x7fffffff > 0x7f800000 then 0x7fc00000 else r
    h := h * (0x100000001b3 : UInt64) + (r.toUInt64 ^^^ (x.toUInt64 <<< 32))
  return h

/-- One step of the benchmark input generator (shared with `native/bench.c`): a 64-bit LCG. -/
@[inline] def lcg (st : UInt64) : UInt64 := st * 6364136223846793005 + 1442695040888963407

/-- A pseudo-random `Float` in `[lo, hi]` from the generator state. -/
@[inline] def uniform (st : UInt64) (lo hi : Float) : Float :=
  (st >>> 11).toFloat * hexf!"0x1p-53" * (hi - lo) + lo

/-- Benchmark loop over `n` pseudo-random `Float` inputs in `[lo, hi]`. -/
@[specialize] def loop64 (f : Float → Float) (lo hi : Float) : Nat → UInt64 → Float → Float
  | 0, _, acc => acc
  | n + 1, st, acc => let st := lcg st; loop64 f lo hi n st (acc + f (uniform st lo hi))

/-- Benchmark loop over `n` pseudo-random `Float32` inputs in `[lo, hi]`. -/
@[specialize] def loop32 (f : Float32 → Float32) (lo hi : Float) : Nat → UInt64 → Float32 → Float32
  | 0, _, acc => acc
  | n + 1, st, acc =>
    let st := lcg st; loop32 f lo hi n st (acc + f (uniform st lo hi).toFloat32)

/-- Benchmark loop over `n` pseudo-random pairs of `Float` inputs. -/
@[specialize] def loop64₂ (f : Float → Float → Float) (lo hi lo' hi' : Float) :
    Nat → UInt64 → Float → Float
  | 0, _, acc => acc
  | n + 1, st, acc =>
    let st := lcg st; let st' := lcg st
    loop64₂ f lo hi lo' hi' n st' (acc + f (uniform st lo hi) (uniform st' lo' hi'))

/-- Benchmark loop over `n` pseudo-random pairs of `Float32` inputs. -/
@[specialize] def loop32₂ (f : Float32 → Float32 → Float32) (lo hi lo' hi' : Float) :
    Nat → UInt64 → Float32 → Float32
  | 0, _, acc => acc
  | n + 1, st, acc =>
    let st := lcg st; let st' := lcg st
    loop32₂ f lo hi lo' hi' n st'
      (acc + f (uniform st lo hi).toFloat32 (uniform st' lo' hi').toFloat32)

def report (name : String) (n : Nat) (t0 t1 : Nat) (acc : Float) : IO Unit :=
  IO.println s!"{name} {(t1 - t0).toFloat / n.toFloat} {acc}"

/-- Times `f` on `n` inputs; inlined so that each call site gets a specialized loop. -/
@[inline] def time64 (sel : List String) (name : String) (n : Nat) (lo hi : Float)
    (f : Float → Float) : IO Unit := do
  unless sel.isEmpty || sel.contains name do return
  let t0 ← IO.monoNanosNow
  let acc := loop64 f lo hi n 0x9e3779b97f4a7c15 0
  let t1 ← IO.monoNanosNow
  report name n t0 t1 acc

@[inline] def time32 (sel : List String) (name : String) (n : Nat) (lo hi : Float)
    (f : Float32 → Float32) : IO Unit := do
  unless sel.isEmpty || sel.contains name do return
  let t0 ← IO.monoNanosNow
  let acc := loop32 f lo hi n 0x9e3779b97f4a7c15 0
  let t1 ← IO.monoNanosNow
  report name n t0 t1 acc.toFloat

@[inline] def time64₂ (sel : List String) (name : String) (n : Nat) (lo hi lo' hi' : Float)
    (f : Float → Float → Float) : IO Unit := do
  unless sel.isEmpty || sel.contains name do return
  let t0 ← IO.monoNanosNow
  let acc := loop64₂ f lo hi lo' hi' n 0x9e3779b97f4a7c15 0
  let t1 ← IO.monoNanosNow
  report name n t0 t1 acc

@[inline] def time32₂ (sel : List String) (name : String) (n : Nat) (lo hi lo' hi' : Float)
    (f : Float32 → Float32 → Float32) : IO Unit := do
  unless sel.isEmpty || sel.contains name do return
  let t0 ← IO.monoNanosNow
  let acc := loop32₂ f lo hi lo' hi' n 0x9e3779b97f4a7c15 0
  let t1 ← IO.monoNanosNow
  report name n t0 t1 acc.toFloat

/-- Prints `name ns/call checksum` for each function; `native/bench.c` uses the same inputs. -/
def bench (n : Nat) (sel : List String) : IO UInt32 := do
  time32 sel "f32.none" n (-1) 1 id
  time32 sel "f32.expm1" n (-20) 20 Float32.crExpm1
  time32 sel "f32.log1p" n (-0.9) 100 Float32.crLog1p
  time32 sel "f32.cbrt" n (-1000) 1000 Float32.crCbrt
  time32 sel "f32.exp" n (-80) 80 Float32.crExp
  time32 sel "f32.exp2" n (-120) 120 Float32.crExp2
  time32 sel "f32.log" n 0.001 1000 Float32.crLog
  time32 sel "f32.log2" n 0.001 1000 Float32.crLog2
  time32 sel "f32.log10" n 0.001 1000 Float32.crLog10
  time32 sel "f32.sinh" n (-20) 20 Float32.crSinh
  time32 sel "f32.cosh" n (-20) 20 Float32.crCosh
  time32 sel "f32.tanh" n (-10) 10 Float32.crTanh
  time32 sel "f32.asinh" n (-1000) 1000 Float32.crAsinh
  time32 sel "f32.acosh" n 1 1000 Float32.crAcosh
  time32 sel "f32.atanh" n (-0.99) 0.99 Float32.crAtanh
  time32 sel "f32.asin" n (-1) 1 Float32.crAsin
  time32 sel "f32.acos" n (-1) 1 Float32.crAcos
  time32 sel "f32.atan" n (-100) 100 Float32.crAtan
  time32 sel "f32.sin" n (-10) 10 Float32.crSin
  time32 sel "f32.cos" n (-10) 10 Float32.crCos
  time32 sel "f32.tan" n (-10) 10 Float32.crTan
  time32₂ sel "f32.hypot" n (-100) 100 (-100) 100 Float32.crHypot
  time32₂ sel "f32.atan2" n (-100) 100 (-100) 100 Float32.crAtan2
  time32₂ sel "f32.pow" n 0.1 10 (-20) 20 Float32.crPow
  time64 sel "f64.none" n (-1) 1 id
  time64 sel "f64.expm1" n (-20) 20 Float.crExpm1
  time64 sel "f64.log1p" n (-0.9) 100 Float.crLog1p
  time64 sel "f64.cbrt" n (-1000) 1000 Float.crCbrt
  time64 sel "f64.exp" n (-80) 80 Float.crExp
  time64 sel "f64.exp2" n (-120) 120 Float.crExp2
  time64 sel "f64.log" n 0.001 1000 Float.crLog
  time64 sel "f64.log2" n 0.001 1000 Float.crLog2
  time64 sel "f64.log10" n 0.001 1000 Float.crLog10
  time64 sel "f64.sinh" n (-20) 20 Float.crSinh
  time64 sel "f64.cosh" n (-20) 20 Float.crCosh
  time64 sel "f64.tanh" n (-10) 10 Float.crTanh
  time64 sel "f64.asinh" n (-1000) 1000 Float.crAsinh
  time64 sel "f64.acosh" n 1 1000 Float.crAcosh
  time64 sel "f64.atanh" n (-0.99) 0.99 Float.crAtanh
  time64 sel "f64.asin" n (-1) 1 Float.crAsin
  time64 sel "f64.acos" n (-1) 1 Float.crAcos
  time64 sel "f64.atan" n (-100) 100 Float.crAtan
  time64 sel "f64.sin" n (-10) 10 Float.crSin
  time64 sel "f64.cos" n (-10) 10 Float.crCos
  time64 sel "f64.tan" n (-10) 10 Float.crTan
  time64₂ sel "f64.hypot" n (-100) 100 (-100) 100 Float.crHypot
  time64₂ sel "f64.atan2" n (-100) 100 (-100) 100 Float.crAtan2
  time64₂ sel "f64.pow" n 0.1 10 (-20) 20 Float.crPow
  return 0

/-- Checks that `CRMath.widen` and `CRMath.narrow`, which compile to C casts, agree with their
logical models `Float32.toFloatExact` and `Float.toFloat32RN` (run bit by bit), on the `Float32`
inputs with index in block `blk` (`2 ^ 20` inputs): `widen` on each input `x`; `narrow` on `x`, on
the midpoint above it (a tie for normal `x`) and on the two `Float`s next to that midpoint; and
`narrow` on `2 ^ 12` random `Float` bit patterns. Returns the number of mismatches; NaNs compare equal. -/
def convBlock (blk : UInt32) : IO Nat := do
  let same64 (a b : Float) := a.toBits == b.toBits || (a.isNaN && b.isNaN)
  let same32 (a b : Float32) := a.toBits == b.toBits || (a.isNaN && b.isNaN)
  let mut bad := 0
  for i in [0:1 <<< 20] do
    let x := (blk <<< 20) + i.toUInt32
    let f := Float32.ofBits x
    let w := CRMath.widen f
    unless same64 w f.toFloatExact do
      bad := bad + 1
      if bad ≤ 10 then IO.println s!"MISMATCH widen {hexN 8 x.toUInt64}"
    let m := w.toBits + ((1 : UInt64) <<< 28)
    for b in [w.toBits, m - 1, m, m + 1] do
      let d := Float.ofBits b
      unless same32 (CRMath.narrow d) d.toFloat32RN do
        bad := bad + 1
        if bad ≤ 10 then IO.println s!"MISMATCH narrow {hexN 16 b}"
  let mut st : UInt64 := 0x9e3779b97f4a7c15 + blk.toUInt64
  for _ in [0:1 <<< 12] do
    st := lcg st
    let d := Float.ofBits st
    unless same32 (CRMath.narrow d) d.toFloat32RN do
      bad := bad + 1
      if bad ≤ 10 then IO.println s!"MISMATCH narrow {hexN 16 st}"
  return bad

def main : List String → IO UInt32
  | ["vec", name, p] => do
    match unary64.lookup name with
    | some f => vecWith p 1 isNaN64 16 fun a => (f (Float.ofBits a[0]!)).toBits
    | none =>
      let f ← find binary64 name
      vecWith p 2 isNaN64 16 fun a => (f (Float.ofBits a[0]!) (Float.ofBits a[1]!)).toBits
  | ["vec32", name, p] => do
    match unary32.lookup name with
    | some f => vecWith p 1 isNaN32 8 fun a => (f (Float32.ofBits a[0]!.toUInt32)).toBits.toUInt64
    | none =>
      let f ← find binary32 name
      vecWith p 2 isNaN32 8 fun a =>
        (f (Float32.ofBits a[0]!.toUInt32) (Float32.ofBits a[1]!.toUInt32)).toBits.toUInt64
  | ["bits", name] => do
    match unary64.lookup name with
    | some f => bits fun a => (f (Float.ofBits a[0]!)).toBits
    | none =>
      let f ← find binary64 name
      bits fun a => (f (Float.ofBits a[0]!) (Float.ofBits a[1]!)).toBits
  | ["bits32", name] => do
    let f ← find binary32 name
    bits fun a =>
      (f (Float32.ofBits a[0]!.toUInt32) (Float32.ofBits a[1]!.toUInt32)).toBits.toUInt64
  | ["hash32", name, a, b] => do
    let f ← find unary32 name
    for blk in [a.toNat!:b.toNat!] do
      IO.println s!"{blk} {blockHash32 f blk.toUInt32}"
    return 0
  | "bench" :: n :: sel => bench n.toNat! sel
  | ["conv", a, b] => do
    let mut bad := 0
    for blk in [a.toNat!:b.toNat!] do
      bad := bad + (← convBlock blk.toUInt32)
    IO.println s!"{bad} mismatches"
    return if bad == 0 then 0 else 1
  | _ => do
    IO.println <| "usage: crmath-check (vec F FILE | vec32 F FILE | bits F | hash32 F A B | " ++
      "conv A B | bench N [F...])"
    return 2
