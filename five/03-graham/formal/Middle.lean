import Numbers
namespace PrimeWindows
namespace Middle
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def common : Nat := fac 11 0
theorem common_gt : 1 < common := by decide +kernel
theorem common_dvd : divs 0 2048 common := fac_spec 11 0
def data0 : Nat := proposeBlock "payload/Middle.bin" at 0 depth 12
theorem check0 : Range 2048 1078308 :=
  ticket 2048 12 data0 2048 1078308 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Middle.bin" at 4096 depth 10
theorem check1 : Range 1078308 1668458 :=
  ticket 2048 10 data1 1078308 1668458 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Middle.bin" at 5120 depth 9
theorem check2 : Range 1668458 2011799 :=
  ticket 2048 9 data2 1668458 2011799 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Middle.bin" at 5632 depth 6
theorem check3 : Range 2011799 2057078 :=
  ticket 2048 6 data3 2011799 2057078 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Middle.bin" at 5696 depth 5
theorem check4 : Range 2057078 2079921 :=
  ticket 2048 5 data4 2057078 2079921 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Middle.bin" at 5728 depth 4
theorem check5 : Range 2079921 2091360 :=
  ticket 2048 4 data5 2079921 2091360 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Middle.bin" at 5744 depth 3
theorem check6 : Range 2091360 2097108 :=
  ticket 2048 3 data6 2091360 2097108 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Middle.bin" at 5752 depth 0
theorem check7 : Range 2097108 2097152 :=
  ticket 2048 0 data7 2097108 2097152 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 2048 2097152 := (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7)))
end Middle
end PrimeWindows
#print axioms PrimeWindows.Middle.covers
