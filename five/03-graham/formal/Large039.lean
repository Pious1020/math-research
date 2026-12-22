import Factorial
namespace PrimeWindows
namespace Large039
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large039.bin" at 0 depth 13
theorem check0 : Range 1636399821968 1641643150679 :=
  ticket 2113536 13 data0 1636399821968 1641643150679 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large039.bin" at 8192 depth 13
theorem check1 : Range 1641643150679 1646894895413 :=
  ticket 2113536 13 data1 1641643150679 1646894895413 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large039.bin" at 16384 depth 13
theorem check2 : Range 1646894895413 1652154778673 :=
  ticket 2113536 13 data2 1646894895413 1652154778673 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large039.bin" at 24576 depth 13
theorem check3 : Range 1652154778673 1657423507139 :=
  ticket 2113536 13 data3 1652154778673 1657423507139 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large039.bin" at 32768 depth 13
theorem check4 : Range 1657423507139 1662700739666 :=
  ticket 2113536 13 data4 1657423507139 1662700739666 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large039.bin" at 40960 depth 13
theorem check5 : Range 1662700739666 1667985853305 :=
  ticket 2113536 13 data5 1662700739666 1667985853305 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large039.bin" at 49152 depth 13
theorem check6 : Range 1667985853305 1673279514234 :=
  ticket 2113536 13 data6 1667985853305 1673279514234 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large039.bin" at 57344 depth 13
theorem check7 : Range 1673279514234 1678581703530 :=
  ticket 2113536 13 data7 1673279514234 1678581703530 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large039.bin" at 65536 depth 13
theorem check8 : Range 1678581703530 1683892106346 :=
  ticket 2113536 13 data8 1678581703530 1683892106346 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large039.bin" at 73728 depth 13
theorem check9 : Range 1683892106346 1689211144475 :=
  ticket 2113536 13 data9 1683892106346 1689211144475 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large039.bin" at 81920 depth 13
theorem check10 : Range 1689211144475 1694538194319 :=
  ticket 2113536 13 data10 1689211144475 1694538194319 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large039.bin" at 90112 depth 13
theorem check11 : Range 1694538194319 1699873281789 :=
  ticket 2113536 13 data11 1694538194319 1699873281789 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large039.bin" at 98304 depth 13
theorem check12 : Range 1699873281789 1705217394650 :=
  ticket 2113536 13 data12 1699873281789 1705217394650 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large039.bin" at 106496 depth 13
theorem check13 : Range 1705217394650 1710569599806 :=
  ticket 2113536 13 data13 1705217394650 1710569599806 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large039.bin" at 114688 depth 13
theorem check14 : Range 1710569599806 1715930570411 :=
  ticket 2113536 13 data14 1710569599806 1715930570411 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large039.bin" at 122880 depth 13
theorem check15 : Range 1715930570411 1721299675856 :=
  ticket 2113536 13 data15 1715930570411 1721299675856 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 1636399821968 1721299675856 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large039
end PrimeWindows
#print axioms PrimeWindows.Large039.covers
