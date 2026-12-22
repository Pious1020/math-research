import Factorial
namespace PrimeWindows
namespace Large045
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large045.bin" at 0 depth 13
theorem check0 : Range 2178002556456 2184050838225 :=
  ticket 2113536 13 data0 2178002556456 2184050838225 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large045.bin" at 8192 depth 13
theorem check1 : Range 2184050838225 2190107175020 :=
  ticket 2113536 13 data1 2184050838225 2190107175020 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large045.bin" at 16384 depth 13
theorem check2 : Range 2190107175020 2196172628178 :=
  ticket 2113536 13 data2 2190107175020 2196172628178 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large045.bin" at 24576 depth 13
theorem check3 : Range 2196172628178 2202246632508 :=
  ticket 2113536 13 data3 2196172628178 2202246632508 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large045.bin" at 32768 depth 13
theorem check4 : Range 2202246632508 2208327915038 :=
  ticket 2113536 13 data4 2202246632508 2208327915038 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large045.bin" at 40960 depth 13
theorem check5 : Range 2208327915038 2214418501703 :=
  ticket 2113536 13 data5 2208327915038 2214418501703 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large045.bin" at 49152 depth 12
theorem check6 : Range 2214418501703 2217466983654 :=
  ticket 2113536 12 data6 2214418501703 2217466983654 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large045.bin" at 53248 depth 11
theorem check7 : Range 2217466983654 2218992072975 :=
  ticket 2113536 11 data7 2217466983654 2218992072975 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large045.bin" at 55296 depth 10
theorem check8 : Range 2218992072975 2219754814346 :=
  ticket 2113536 10 data8 2218992072975 2219754814346 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large045.bin" at 56320 depth 8
theorem check9 : Range 2219754814346 2219945520168 :=
  ticket 2113536 8 data9 2219754814346 2219945520168 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large045.bin" at 56576 depth 6
theorem check10 : Range 2219945520168 2219993197871 :=
  ticket 2113536 6 data10 2219945520168 2219993197871 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large045.bin" at 56640 depth 3
theorem check11 : Range 2219993197871 2219999157654 :=
  ticket 2113536 3 data11 2219993197871 2219999157654 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large045.bin" at 56648 depth 1
theorem check12 : Range 2219999157654 2220000000000 :=
  ticket 2113536 1 data12 2219999157654 2220000000000 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 2178002556456 2220000000000 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) check12))
end Large045
end PrimeWindows
#print axioms PrimeWindows.Large045.covers
