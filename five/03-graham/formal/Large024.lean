import Factorial
namespace PrimeWindows
namespace Large024
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large024.bin" at 0 depth 13
theorem check0 : Range 620535617690 623766297198 :=
  ticket 2113536 13 data0 620535617690 623766297198 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large024.bin" at 8192 depth 13
theorem check1 : Range 623766297198 627005008020 :=
  ticket 2113536 13 data1 623766297198 627005008020 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large024.bin" at 16384 depth 13
theorem check2 : Range 627005008020 630252065270 :=
  ticket 2113536 13 data2 627005008020 630252065270 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large024.bin" at 24576 depth 13
theorem check3 : Range 630252065270 633507620688 :=
  ticket 2113536 13 data3 630252065270 633507620688 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large024.bin" at 32768 depth 13
theorem check4 : Range 633507620688 636771849251 :=
  ticket 2113536 13 data4 633507620688 636771849251 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large024.bin" at 40960 depth 13
theorem check5 : Range 636771849251 640044448604 :=
  ticket 2113536 13 data5 636771849251 640044448604 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large024.bin" at 49152 depth 13
theorem check6 : Range 640044448604 643325055606 :=
  ticket 2113536 13 data6 640044448604 643325055606 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large024.bin" at 57344 depth 13
theorem check7 : Range 643325055606 646614218469 :=
  ticket 2113536 13 data7 643325055606 646614218469 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large024.bin" at 65536 depth 13
theorem check8 : Range 646614218469 649911998889 :=
  ticket 2113536 13 data8 646614218469 649911998889 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large024.bin" at 73728 depth 13
theorem check9 : Range 649911998889 653217851706 :=
  ticket 2113536 13 data9 649911998889 653217851706 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large024.bin" at 81920 depth 13
theorem check10 : Range 653217851706 656532156849 :=
  ticket 2113536 13 data10 653217851706 656532156849 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large024.bin" at 90112 depth 13
theorem check11 : Range 656532156849 659855057843 :=
  ticket 2113536 13 data11 656532156849 659855057843 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large024.bin" at 98304 depth 13
theorem check12 : Range 659855057843 663186388505 :=
  ticket 2113536 13 data12 659855057843 663186388505 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large024.bin" at 106496 depth 13
theorem check13 : Range 663186388505 666526003911 :=
  ticket 2113536 13 data13 663186388505 666526003911 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large024.bin" at 114688 depth 13
theorem check14 : Range 666526003911 669874092801 :=
  ticket 2113536 13 data14 666526003911 669874092801 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large024.bin" at 122880 depth 13
theorem check15 : Range 669874092801 673230381816 :=
  ticket 2113536 13 data15 669874092801 673230381816 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 620535617690 673230381816 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large024
end PrimeWindows
#print axioms PrimeWindows.Large024.covers
