import Factorial
namespace PrimeWindows
namespace Large036
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large036.bin" at 0 depth 13
theorem check0 : Range 1394580170666 1399421309463 :=
  ticket 2113536 13 data0 1394580170666 1399421309463 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large036.bin" at 8192 depth 13
theorem check1 : Range 1399421309463 1404270604640 :=
  ticket 2113536 13 data1 1399421309463 1404270604640 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large036.bin" at 16384 depth 13
theorem check2 : Range 1404270604640 1409128079874 :=
  ticket 2113536 13 data2 1404270604640 1409128079874 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large036.bin" at 24576 depth 13
theorem check3 : Range 1409128079874 1413994193336 :=
  ticket 2113536 13 data3 1409128079874 1413994193336 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large036.bin" at 32768 depth 13
theorem check4 : Range 1413994193336 1418868610611 :=
  ticket 2113536 13 data4 1413994193336 1418868610611 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large036.bin" at 40960 depth 13
theorem check5 : Range 1418868610611 1423751335274 :=
  ticket 2113536 13 data5 1418868610611 1423751335274 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large036.bin" at 49152 depth 13
theorem check6 : Range 1423751335274 1428642395613 :=
  ticket 2113536 13 data6 1423751335274 1428642395613 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large036.bin" at 57344 depth 13
theorem check7 : Range 1428642395613 1433541821760 :=
  ticket 2113536 13 data7 1428642395613 1433541821760 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large036.bin" at 65536 depth 13
theorem check8 : Range 1433541821760 1438449644238 :=
  ticket 2113536 13 data8 1433541821760 1438449644238 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large036.bin" at 73728 depth 13
theorem check9 : Range 1438449644238 1443365893094 :=
  ticket 2113536 13 data9 1438449644238 1443365893094 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large036.bin" at 81920 depth 13
theorem check10 : Range 1443365893094 1448290371935 :=
  ticket 2113536 13 data10 1443365893094 1448290371935 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large036.bin" at 90112 depth 13
theorem check11 : Range 1448290371935 1453223689281 :=
  ticket 2113536 13 data11 1448290371935 1453223689281 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large036.bin" at 98304 depth 13
theorem check12 : Range 1453223689281 1458164947679 :=
  ticket 2113536 13 data12 1453223689281 1458164947679 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large036.bin" at 106496 depth 13
theorem check13 : Range 1458164947679 1463114781819 :=
  ticket 2113536 13 data13 1458164947679 1463114781819 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large036.bin" at 114688 depth 13
theorem check14 : Range 1463114781819 1468073213871 :=
  ticket 2113536 13 data14 1463114781819 1468073213871 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large036.bin" at 122880 depth 13
theorem check15 : Range 1468073213871 1473039675780 :=
  ticket 2113536 13 data15 1468073213871 1473039675780 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 1394580170666 1473039675780 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large036
end PrimeWindows
#print axioms PrimeWindows.Large036.covers
