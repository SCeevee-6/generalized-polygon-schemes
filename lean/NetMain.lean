import GO24.Net
open GO24.Net
def main : IO Unit := do
  let t0 ← IO.monoMsNow
  let J := joined (← pure ())
  let C := cells ()
  let H := parseHints ()
  IO.println s!"joined {J.size} {J.foldl (· + ·) 0} hints {H.size} {(← IO.monoMsNow) - t0} ms"
  (← IO.getStdout).flush
  -- control: without hints, words that need forced paths must survive
  let hard := (H.toList.map (·.1)).toArray.qsort (· < ·) |>.toList.take 40
  let kept := hard.filter fun k => !excluded J C (digit k) []
  IO.println s!"control: {kept.length} of {hard.length} hinted words survive without hints"
  let mut bad : List Nat := []
  let mut n := 0
  for k in List.range 19683 do
    if excluded J C (digit k) ((H.get? k).getD []) then n := n+1 else bad := k :: bad
    if k % 2000 == 0 then do IO.eprintln s!"{k} {bad.length} {(← IO.monoMsNow) - t0}"
  IO.println s!"excluded {n} failed {bad.length} {bad.take 10} {(← IO.monoMsNow) - t0} ms"
