import GO24.Check
open GO24.Check
def main : IO UInt32 := do
  let p := run true
  IO.println s!"point {repr p}"
  let l := run false
  IO.println s!"line {repr l}"
  let total := 2925 * (p.largest + l.largest)
  IO.println s!"required {600 * anchor} upper {total}"
  return if p.valid && l.valid && total < 600 * anchor then 0 else 1
