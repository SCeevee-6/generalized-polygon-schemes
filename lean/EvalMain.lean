import GO24.Score
open GO24.Check
/-- Times the two finite evaluations used by `GO24.Eval`. -/
def main : IO UInt32 := do
  let t0 ← IO.monoMsNow
  let l := lineOK ()
  IO.println s!"lineOK {l}"
  let t1 ← IO.monoMsNow
  IO.println s!"{t1 - t0} ms"
  let p := pointOK ()
  IO.println s!"pointOK {p}"
  let t2 ← IO.monoMsNow
  IO.println s!"{t2 - t1} ms"
  return if l && p then 0 else 1
