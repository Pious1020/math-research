import Numbers
namespace PrimeWindows
namespace Short5
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 6 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 64 common := fac_spec 6 0
def data0 : Nat := proposeBlock "payload/Short5.bin" at 0 depth 6
theorem check0 : Range 128 663 :=
  ticket 64 6 data0 128 663 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Short5.bin" at 64 depth 0
theorem check1 : Range 663 677 :=
  ticket 64 0 data1 663 677 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 128 677 := (merge check0 check1)
end Short5
end PrimeWindows
#print axioms PrimeWindows.Short5.covers
