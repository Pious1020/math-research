import Ticket

namespace PrimeWindows

/- The following elaborators only supply proposed natural number literals.
All properties of those numbers are checked by theorems using kernel reduction. -/
open Lean Elab Term in
elab "proposeFactor " n:num " from " s:num : term =>
  return mkRawNatLit (fac n.getNat s.getNat)

open Lean Elab Term in
elab "proposeTotal" : term =>
  return mkRawNatLit (fac 21 0 * fac 14 (2^21))

def unpack (b : ByteArray) : Nat → Nat → Nat
  | 0, i => (List.range 8).foldr (fun j s => s * 256 + (b[8*i+j]!).toNat) 0
  | n+1, i => unpack b n i + ((unpack b n (i + 2^n)) <<< (43 * 2^n))

open Lean Elab Term in
elab "proposeBlock " path:str " at " i:num " depth " n:num : term => do
  let b ← IO.FS.readBinFile path.getString
  return mkRawNatLit (unpack b n.getNat i.getNat)

end PrimeWindows
