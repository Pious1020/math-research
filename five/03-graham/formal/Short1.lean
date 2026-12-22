import Numbers
namespace PrimeWindows
namespace Short1
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 2 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 4 common := fac_spec 2 0
def data0 : Nat := proposeBlock "payload/Short1.bin" at 0 depth 1
theorem check0 : Range 2 5 :=
  ticket 4 1 data0 2 5 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Short1.bin" at 2 depth 0
theorem check1 : Range 5 7 :=
  ticket 4 0 data1 5 7 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 2 7 := (merge check0 check1)
end Short1
end PrimeWindows
#print axioms PrimeWindows.Short1.covers
