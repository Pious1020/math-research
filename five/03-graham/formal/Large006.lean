import Factorial
namespace PrimeWindows
namespace Large006
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large006.bin" at 0 depth 13
theorem check0 : Range 39190917066 40005891219 :=
  ticket 2113536 13 data0 39190917066 40005891219 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large006.bin" at 8192 depth 13
theorem check1 : Range 40005891219 40829252591 :=
  ticket 2113536 13 data1 40005891219 40829252591 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large006.bin" at 16384 depth 13
theorem check2 : Range 40829252591 41661003339 :=
  ticket 2113536 13 data2 40829252591 41661003339 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large006.bin" at 24576 depth 13
theorem check3 : Range 41661003339 42501138794 :=
  ticket 2113536 13 data3 41661003339 42501138794 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large006.bin" at 32768 depth 13
theorem check4 : Range 42501138794 43349663061 :=
  ticket 2113536 13 data4 42501138794 43349663061 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large006.bin" at 40960 depth 13
theorem check5 : Range 43349663061 44206500339 :=
  ticket 2113536 13 data5 43349663061 44206500339 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large006.bin" at 49152 depth 13
theorem check6 : Range 44206500339 45071799563 :=
  ticket 2113536 13 data6 44206500339 45071799563 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large006.bin" at 57344 depth 13
theorem check7 : Range 45071799563 45945484433 :=
  ticket 2113536 13 data7 45071799563 45945484433 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large006.bin" at 65536 depth 13
theorem check8 : Range 45945484433 46827559959 :=
  ticket 2113536 13 data8 45945484433 46827559959 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large006.bin" at 73728 depth 13
theorem check9 : Range 46827559959 47717916288 :=
  ticket 2113536 13 data9 46827559959 47717916288 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large006.bin" at 81920 depth 13
theorem check10 : Range 47717916288 48616764516 :=
  ticket 2113536 13 data10 47717916288 48616764516 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large006.bin" at 90112 depth 13
theorem check11 : Range 48616764516 49524000243 :=
  ticket 2113536 13 data11 48616764516 49524000243 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large006.bin" at 98304 depth 13
theorem check12 : Range 49524000243 50439624600 :=
  ticket 2113536 13 data12 49524000243 50439624600 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large006.bin" at 106496 depth 13
theorem check13 : Range 50439624600 51363633386 :=
  ticket 2113536 13 data13 50439624600 51363633386 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large006.bin" at 114688 depth 13
theorem check14 : Range 51363633386 52295931134 :=
  ticket 2113536 13 data14 51363633386 52295931134 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large006.bin" at 122880 depth 13
theorem check15 : Range 52295931134 53236716950 :=
  ticket 2113536 13 data15 52295931134 53236716950 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 39190917066 53236716950 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large006
end PrimeWindows
#print axioms PrimeWindows.Large006.covers
