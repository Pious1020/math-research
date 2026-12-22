import Numbers
namespace PrimeWindows
namespace Short2
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 3 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 8 common := fac_spec 3 0
def data0 : Nat := proposeBlock "payload/Short2.bin" at 0 depth 3
theorem check0 : Range 7 23 :=
  ticket 8 3 data0 7 23 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Short2.bin" at 8 depth 1
theorem check1 : Range 23 29 :=
  ticket 8 1 data1 23 29 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Short2.bin" at 10 depth 0
theorem check2 : Range 29 32 :=
  ticket 8 0 data2 29 32 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 7 32 := (merge (merge check0 check1) check2)
end Short2
end PrimeWindows
#print axioms PrimeWindows.Short2.covers
