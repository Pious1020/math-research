import Factorial
namespace PrimeWindows
namespace Large038
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large038.bin" at 0 depth 13
theorem check0 : Range 1553646360075 1558755686808 :=
  ticket 2113536 13 data0 1553646360075 1558755686808 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large038.bin" at 8192 depth 13
theorem check1 : Range 1558755686808 1563873599471 :=
  ticket 2113536 13 data1 1558755686808 1563873599471 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large038.bin" at 16384 depth 13
theorem check2 : Range 1563873599471 1568999498171 :=
  ticket 2113536 13 data2 1563873599471 1568999498171 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large038.bin" at 24576 depth 13
theorem check3 : Range 1568999498171 1574133499848 :=
  ticket 2113536 13 data3 1568999498171 1574133499848 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large038.bin" at 32768 depth 13
theorem check4 : Range 1574133499848 1579276373556 :=
  ticket 2113536 13 data4 1574133499848 1579276373556 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large038.bin" at 40960 depth 13
theorem check5 : Range 1579276373556 1584427331001 :=
  ticket 2113536 13 data5 1579276373556 1584427331001 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large038.bin" at 49152 depth 13
theorem check6 : Range 1584427331001 1589587025454 :=
  ticket 2113536 13 data6 1584427331001 1589587025454 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large038.bin" at 57344 depth 13
theorem check7 : Range 1589587025454 1594754852601 :=
  ticket 2113536 13 data7 1589587025454 1594754852601 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large038.bin" at 65536 depth 13
theorem check8 : Range 1594754852601 1599931467045 :=
  ticket 2113536 13 data8 1594754852601 1599931467045 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large038.bin" at 73728 depth 13
theorem check9 : Range 1599931467045 1605115824696 :=
  ticket 2113536 13 data9 1599931467045 1605115824696 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large038.bin" at 81920 depth 13
theorem check10 : Range 1605115824696 1610308662080 :=
  ticket 2113536 13 data10 1605115824696 1610308662080 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large038.bin" at 90112 depth 13
theorem check11 : Range 1610308662080 1615510387479 :=
  ticket 2113536 13 data11 1610308662080 1615510387479 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large038.bin" at 98304 depth 13
theorem check12 : Range 1615510387479 1620720384660 :=
  ticket 2113536 13 data12 1615510387479 1620720384660 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large038.bin" at 106496 depth 13
theorem check13 : Range 1620720384660 1625938682355 :=
  ticket 2113536 13 data13 1620720384660 1625938682355 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large038.bin" at 114688 depth 13
theorem check14 : Range 1625938682355 1631164882076 :=
  ticket 2113536 13 data14 1625938682355 1631164882076 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large038.bin" at 122880 depth 13
theorem check15 : Range 1631164882076 1636399821968 :=
  ticket 2113536 13 data15 1631164882076 1636399821968 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 1553646360075 1636399821968 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large038
end PrimeWindows
#print axioms PrimeWindows.Large038.covers
