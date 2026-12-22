import Numbers
namespace PrimeWindows
namespace Short6
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 6 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 64 common := fac_spec 6 0
def data0 : Nat := proposeBlock "payload/Short6.bin" at 0 depth 6
theorem check0 : Range 680 1656 :=
  ticket 64 6 data0 680 1656 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Short6.bin" at 64 depth 4
theorem check1 : Range 1656 1973 :=
  ticket 64 4 data1 1656 1973 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Short6.bin" at 80 depth 2
theorem check2 : Range 1973 2048 :=
  ticket 64 2 data2 1973 2048 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 680 2048 := (merge (merge check0 check1) check2)
end Short6
end PrimeWindows
#print axioms PrimeWindows.Short6.covers
