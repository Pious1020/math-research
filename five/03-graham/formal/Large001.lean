import Factorial
namespace PrimeWindows
namespace Large001
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large001.bin" at 0 depth 13
theorem check0 : Range 1167244016 1311297425 :=
  ticket 2113536 13 data0 1167244016 1311297425 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large001.bin" at 8192 depth 13
theorem check1 : Range 1311297425 1463733956 :=
  ticket 2113536 13 data1 1311297425 1463733956 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large001.bin" at 16384 depth 13
theorem check2 : Range 1463733956 1624554338 :=
  ticket 2113536 13 data2 1463733956 1624554338 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large001.bin" at 24576 depth 13
theorem check3 : Range 1624554338 1793759735 :=
  ticket 2113536 13 data3 1624554338 1793759735 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large001.bin" at 32768 depth 13
theorem check4 : Range 1793759735 1971347300 :=
  ticket 2113536 13 data4 1793759735 1971347300 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large001.bin" at 40960 depth 13
theorem check5 : Range 1971347300 2157322343 :=
  ticket 2113536 13 data5 1971347300 2157322343 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large001.bin" at 49152 depth 13
theorem check6 : Range 2157322343 2351680224 :=
  ticket 2113536 13 data6 2157322343 2351680224 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large001.bin" at 57344 depth 13
theorem check7 : Range 2351680224 2554422585 :=
  ticket 2113536 13 data7 2351680224 2554422585 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large001.bin" at 65536 depth 13
theorem check8 : Range 2554422585 2765550435 :=
  ticket 2113536 13 data8 2554422585 2765550435 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large001.bin" at 73728 depth 13
theorem check9 : Range 2765550435 2985064130 :=
  ticket 2113536 13 data9 2765550435 2985064130 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large001.bin" at 81920 depth 13
theorem check10 : Range 2985064130 3212961176 :=
  ticket 2113536 13 data10 2985064130 3212961176 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large001.bin" at 90112 depth 13
theorem check11 : Range 3212961176 3449243834 :=
  ticket 2113536 13 data11 3212961176 3449243834 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large001.bin" at 98304 depth 13
theorem check12 : Range 3449243834 3693912318 :=
  ticket 2113536 13 data12 3449243834 3693912318 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large001.bin" at 106496 depth 13
theorem check13 : Range 3693912318 3946966473 :=
  ticket 2113536 13 data13 3693912318 3946966473 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large001.bin" at 114688 depth 13
theorem check14 : Range 3946966473 4208405718 :=
  ticket 2113536 13 data14 3946966473 4208405718 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large001.bin" at 122880 depth 13
theorem check15 : Range 4208405718 4478219736 :=
  ticket 2113536 13 data15 4208405718 4478219736 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 1167244016 4478219736 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large001
end PrimeWindows
#print axioms PrimeWindows.Large001.covers
