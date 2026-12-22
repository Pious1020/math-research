import Numbers
namespace PrimeWindows
namespace Short0
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 1 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 2 common := fac_spec 1 0
def data0 : Nat := proposeBlock "payload/Short0.bin" at 0 depth 0
theorem check0 : Range 1 2 :=
  ticket 2 0 data0 1 2 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 1 2 := check0
end Short0
end PrimeWindows
#print axioms PrimeWindows.Short0.covers
