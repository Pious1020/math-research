import Factorial
namespace PrimeWindows
namespace Large005
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large005.bin" at 0 depth 13
theorem check0 : Range 27292219869 27972997808 :=
  ticket 2113536 13 data0 27292219869 27972997808 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large005.bin" at 8192 depth 13
theorem check1 : Range 27972997808 28662161994 :=
  ticket 2113536 13 data1 27972997808 28662161994 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large005.bin" at 16384 depth 13
theorem check2 : Range 28662161994 29359714634 :=
  ticket 2113536 13 data2 28662161994 29359714634 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large005.bin" at 24576 depth 13
theorem check3 : Range 29359714634 30065652236 :=
  ticket 2113536 13 data3 29359714634 30065652236 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large005.bin" at 32768 depth 13
theorem check4 : Range 30065652236 30779927690 :=
  ticket 2113536 13 data4 30065652236 30779927690 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large005.bin" at 40960 depth 13
theorem check5 : Range 30779927690 31502640008 :=
  ticket 2113536 13 data5 30779927690 31502640008 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large005.bin" at 49152 depth 13
theorem check6 : Range 31502640008 32233740699 :=
  ticket 2113536 13 data6 31502640008 32233740699 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large005.bin" at 57344 depth 13
theorem check7 : Range 32233740699 32973227088 :=
  ticket 2113536 13 data7 32233740699 32973227088 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large005.bin" at 65536 depth 13
theorem check8 : Range 32973227088 33721101336 :=
  ticket 2113536 13 data8 32973227088 33721101336 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large005.bin" at 73728 depth 13
theorem check9 : Range 33721101336 34477362701 :=
  ticket 2113536 13 data9 33721101336 34477362701 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large005.bin" at 81920 depth 13
theorem check10 : Range 34477362701 35241943053 :=
  ticket 2113536 13 data10 34477362701 35241943053 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large005.bin" at 90112 depth 13
theorem check11 : Range 35241943053 36014979363 :=
  ticket 2113536 13 data11 35241943053 36014979363 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large005.bin" at 98304 depth 13
theorem check12 : Range 36014979363 36796403580 :=
  ticket 2113536 13 data12 36014979363 36796403580 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large005.bin" at 106496 depth 13
theorem check13 : Range 36796403580 37586216028 :=
  ticket 2113536 13 data13 36796403580 37586216028 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large005.bin" at 114688 depth 13
theorem check14 : Range 37586216028 38384414609 :=
  ticket 2113536 13 data14 37586216028 38384414609 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large005.bin" at 122880 depth 13
theorem check15 : Range 38384414609 39190917066 :=
  ticket 2113536 13 data15 38384414609 39190917066 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 27292219869 39190917066 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large005
end PrimeWindows
#print axioms PrimeWindows.Large005.covers
