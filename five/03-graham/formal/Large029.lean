import Factorial
namespace PrimeWindows
namespace Large029
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large029.bin" at 0 depth 13
theorem check0 : Range 905481551970 909383144363 :=
  ticket 2113536 13 data0 905481551970 909383144363 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large029.bin" at 8192 depth 13
theorem check1 : Range 909383144363 913293221229 :=
  ticket 2113536 13 data1 909383144363 913293221229 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large029.bin" at 16384 depth 13
theorem check2 : Range 913293221229 917211383790 :=
  ticket 2113536 13 data2 913293221229 917211383790 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large029.bin" at 24576 depth 13
theorem check3 : Range 917211383790 921138175515 :=
  ticket 2113536 13 data3 917211383790 921138175515 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large029.bin" at 32768 depth 13
theorem check4 : Range 921138175515 925073198706 :=
  ticket 2113536 13 data4 921138175515 925073198706 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large029.bin" at 40960 depth 13
theorem check5 : Range 925073198706 929016518450 :=
  ticket 2113536 13 data5 925073198706 929016518450 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large029.bin" at 49152 depth 13
theorem check6 : Range 929016518450 932968207998 :=
  ticket 2113536 13 data6 929016518450 932968207998 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large029.bin" at 57344 depth 13
theorem check7 : Range 932968207998 936928339680 :=
  ticket 2113536 13 data7 932968207998 936928339680 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large029.bin" at 65536 depth 13
theorem check8 : Range 936928339680 940897154304 :=
  ticket 2113536 13 data8 936928339680 940897154304 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large029.bin" at 73728 depth 13
theorem check9 : Range 940897154304 944874184323 :=
  ticket 2113536 13 data9 940897154304 944874184323 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large029.bin" at 81920 depth 13
theorem check10 : Range 944874184323 948859310211 :=
  ticket 2113536 13 data10 944874184323 948859310211 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large029.bin" at 90112 depth 13
theorem check11 : Range 948859310211 952853087003 :=
  ticket 2113536 13 data11 948859310211 952853087003 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large029.bin" at 98304 depth 13
theorem check12 : Range 952853087003 956855095268 :=
  ticket 2113536 13 data12 952853087003 956855095268 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large029.bin" at 106496 depth 13
theorem check13 : Range 956855095268 960865400795 :=
  ticket 2113536 13 data13 956855095268 960865400795 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large029.bin" at 114688 depth 13
theorem check14 : Range 960865400795 964884072149 :=
  ticket 2113536 13 data14 960865400795 964884072149 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large029.bin" at 122880 depth 13
theorem check15 : Range 964884072149 968911176119 :=
  ticket 2113536 13 data15 964884072149 968911176119 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 905481551970 968911176119 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large029
end PrimeWindows
#print axioms PrimeWindows.Large029.covers
