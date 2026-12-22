import Numbers
namespace PrimeWindows
namespace Short4
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 4 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 16 common := fac_spec 4 0
def data0 : Nat := proposeBlock "payload/Short4.bin" at 0 depth 3
theorem check0 : Range 63 96 :=
  ticket 16 3 data0 63 96 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Short4.bin" at 8 depth 2
theorem check1 : Range 96 116 :=
  ticket 16 2 data1 96 116 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Short4.bin" at 12 depth 1
theorem check2 : Range 116 125 :=
  ticket 16 1 data2 116 125 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Short4.bin" at 14 depth 0
theorem check3 : Range 125 128 :=
  ticket 16 0 data3 125 128 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 63 128 := (merge (merge check0 check1) (merge check2 check3))
end Short4
end PrimeWindows
#print axioms PrimeWindows.Short4.covers
