import Factorial
namespace PrimeWindows
namespace Large037
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large037.bin" at 0 depth 13
theorem check0 : Range 1473039675780 1478014796795 :=
  ticket 2113536 13 data0 1473039675780 1478014796795 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large037.bin" at 8192 depth 13
theorem check1 : Range 1478014796795 1482997786001 :=
  ticket 2113536 13 data1 1478014796795 1482997786001 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large037.bin" at 16384 depth 13
theorem check2 : Range 1482997786001 1487989453469 :=
  ticket 2113536 13 data2 1482997786001 1487989453469 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large037.bin" at 24576 depth 13
theorem check3 : Range 1487989453469 1492989894474 :=
  ticket 2113536 13 data3 1487989453469 1492989894474 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large037.bin" at 32768 depth 13
theorem check4 : Range 1492989894474 1497998527061 :=
  ticket 2113536 13 data4 1492989894474 1497998527061 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large037.bin" at 40960 depth 13
theorem check5 : Range 1497998527061 1503015379815 :=
  ticket 2113536 13 data5 1497998527061 1503015379815 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large037.bin" at 49152 depth 13
theorem check6 : Range 1503015379815 1508040475395 :=
  ticket 2113536 13 data6 1503015379815 1508040475395 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large037.bin" at 57344 depth 13
theorem check7 : Range 1508040475395 1513074457181 :=
  ticket 2113536 13 data7 1508040475395 1513074457181 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large037.bin" at 65536 depth 13
theorem check8 : Range 1513074457181 1518116501736 :=
  ticket 2113536 13 data8 1513074457181 1518116501736 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large037.bin" at 73728 depth 13
theorem check9 : Range 1518116501736 1523167074359 :=
  ticket 2113536 13 data9 1518116501736 1523167074359 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large037.bin" at 81920 depth 13
theorem check10 : Range 1523167074359 1528226026298 :=
  ticket 2113536 13 data10 1523167074359 1528226026298 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large037.bin" at 90112 depth 13
theorem check11 : Range 1528226026298 1533293383010 :=
  ticket 2113536 13 data11 1528226026298 1533293383010 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large037.bin" at 98304 depth 13
theorem check12 : Range 1533293383010 1538369170583 :=
  ticket 2113536 13 data12 1533293383010 1538369170583 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large037.bin" at 106496 depth 13
theorem check13 : Range 1538369170583 1543453417298 :=
  ticket 2113536 13 data13 1538369170583 1543453417298 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large037.bin" at 114688 depth 13
theorem check14 : Range 1543453417298 1548545593616 :=
  ticket 2113536 13 data14 1543453417298 1548545593616 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large037.bin" at 122880 depth 13
theorem check15 : Range 1548545593616 1553646360075 :=
  ticket 2113536 13 data15 1548545593616 1553646360075 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 1473039675780 1553646360075 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large037
end PrimeWindows
#print axioms PrimeWindows.Large037.covers
