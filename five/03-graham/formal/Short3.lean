import Numbers
namespace PrimeWindows
namespace Short3
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 4 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 16 common := fac_spec 4 0
def data0 : Nat := proposeBlock "payload/Short3.bin" at 0 depth 3
theorem check0 : Range 32 54 :=
  ticket 16 3 data0 32 54 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Short3.bin" at 8 depth 1
theorem check1 : Range 54 61 :=
  ticket 16 1 data1 54 61 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 32 61 := (merge check0 check1)
end Short3
end PrimeWindows
#print axioms PrimeWindows.Short3.covers
