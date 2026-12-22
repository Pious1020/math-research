import Factorial
namespace PrimeWindows
namespace Large015
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large015.bin" at 0 depth 13
theorem check0 : Range 242901939258 244924751238 :=
  ticket 2113536 13 data0 242901939258 244924751238 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large015.bin" at 8192 depth 13
theorem check1 : Range 244924751238 246955947456 :=
  ticket 2113536 13 data1 244924751238 246955947456 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large015.bin" at 16384 depth 13
theorem check2 : Range 246955947456 248995429764 :=
  ticket 2113536 13 data2 246955947456 248995429764 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large015.bin" at 24576 depth 13
theorem check3 : Range 248995429764 251043404681 :=
  ticket 2113536 13 data3 248995429764 251043404681 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large015.bin" at 32768 depth 13
theorem check4 : Range 251043404681 253099648215 :=
  ticket 2113536 13 data4 251043404681 253099648215 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large015.bin" at 40960 depth 13
theorem check5 : Range 253099648215 255164398335 :=
  ticket 2113536 13 data5 253099648215 255164398335 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large015.bin" at 49152 depth 13
theorem check6 : Range 255164398335 257237394426 :=
  ticket 2113536 13 data6 255164398335 257237394426 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large015.bin" at 57344 depth 13
theorem check7 : Range 257237394426 259318922541 :=
  ticket 2113536 13 data7 257237394426 259318922541 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large015.bin" at 65536 depth 13
theorem check8 : Range 259318922541 261408604160 :=
  ticket 2113536 13 data8 259318922541 261408604160 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large015.bin" at 73728 depth 13
theorem check9 : Range 261408604160 263506906191 :=
  ticket 2113536 13 data9 261408604160 263506906191 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large015.bin" at 81920 depth 13
theorem check10 : Range 263506906191 265613440149 :=
  ticket 2113536 13 data10 263506906191 265613440149 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large015.bin" at 90112 depth 13
theorem check11 : Range 265613440149 267728517681 :=
  ticket 2113536 13 data11 265613440149 267728517681 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large015.bin" at 98304 depth 13
theorem check12 : Range 267728517681 269851764795 :=
  ticket 2113536 13 data12 267728517681 269851764795 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large015.bin" at 106496 depth 13
theorem check13 : Range 269851764795 271983617733 :=
  ticket 2113536 13 data13 269851764795 271983617733 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large015.bin" at 114688 depth 13
theorem check14 : Range 271983617733 274123661975 :=
  ticket 2113536 13 data14 271983617733 274123661975 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large015.bin" at 122880 depth 13
theorem check15 : Range 274123661975 276272290620 :=
  ticket 2113536 13 data15 274123661975 276272290620 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 242901939258 276272290620 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large015
end PrimeWindows
#print axioms PrimeWindows.Large015.covers
