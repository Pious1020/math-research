import Factorial
namespace PrimeWindows
namespace Large014
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large014.bin" at 0 depth 13
theorem check0 : Range 211678653024 213567175700 :=
  ticket 2113536 13 data0 211678653024 213567175700 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large014.bin" at 8192 depth 13
theorem check1 : Range 213567175700 215464168455 :=
  ticket 2113536 13 data1 213567175700 215464168455 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large014.bin" at 16384 depth 13
theorem check2 : Range 215464168455 217369462136 :=
  ticket 2113536 13 data2 215464168455 217369462136 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large014.bin" at 24576 depth 13
theorem check3 : Range 217369462136 219283229688 :=
  ticket 2113536 13 data3 217369462136 219283229688 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large014.bin" at 32768 depth 13
theorem check4 : Range 219283229688 221205232760 :=
  ticket 2113536 13 data4 219283229688 221205232760 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large014.bin" at 40960 depth 13
theorem check5 : Range 221205232760 223135774769 :=
  ticket 2113536 13 data5 221205232760 223135774769 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large014.bin" at 49152 depth 13
theorem check6 : Range 223135774769 225074705781 :=
  ticket 2113536 13 data6 223135774769 225074705781 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large014.bin" at 57344 depth 13
theorem check7 : Range 225074705781 227021910765 :=
  ticket 2113536 13 data7 225074705781 227021910765 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large014.bin" at 65536 depth 13
theorem check8 : Range 227021910765 228977618354 :=
  ticket 2113536 13 data8 227021910765 228977618354 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large014.bin" at 73728 depth 13
theorem check9 : Range 228977618354 230941682195 :=
  ticket 2113536 13 data9 228977618354 230941682195 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large014.bin" at 81920 depth 13
theorem check10 : Range 230941682195 232914165189 :=
  ticket 2113536 13 data10 230941682195 232914165189 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large014.bin" at 90112 depth 13
theorem check11 : Range 232914165189 234894838016 :=
  ticket 2113536 13 data11 232914165189 234894838016 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large014.bin" at 98304 depth 13
theorem check12 : Range 234894838016 236884096653 :=
  ticket 2113536 13 data12 234894838016 236884096653 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large014.bin" at 106496 depth 13
theorem check13 : Range 236884096653 238881547961 :=
  ticket 2113536 13 data13 236884096653 238881547961 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large014.bin" at 114688 depth 13
theorem check14 : Range 238881547961 240887583971 :=
  ticket 2113536 13 data14 238881547961 240887583971 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large014.bin" at 122880 depth 13
theorem check15 : Range 240887583971 242901939258 :=
  ticket 2113536 13 data15 240887583971 242901939258 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 211678653024 242901939258 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large014
end PrimeWindows
#print axioms PrimeWindows.Large014.covers
