import Factorial
namespace PrimeWindows
namespace Large032
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large032.bin" at 0 depth 13
theorem check0 : Range 1102212960204 1106516976690 :=
  ticket 2113536 13 data0 1102212960204 1106516976690 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large032.bin" at 8192 depth 13
theorem check1 : Range 1106516976690 1110829290020 :=
  ticket 2113536 13 data1 1106516976690 1110829290020 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large032.bin" at 16384 depth 13
theorem check2 : Range 1110829290020 1115149949631 :=
  ticket 2113536 13 data2 1110829290020 1115149949631 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large032.bin" at 24576 depth 13
theorem check3 : Range 1115149949631 1119479004911 :=
  ticket 2113536 13 data3 1115149949631 1119479004911 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large032.bin" at 32768 depth 13
theorem check4 : Range 1119479004911 1123816505393 :=
  ticket 2113536 13 data4 1119479004911 1123816505393 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large032.bin" at 40960 depth 13
theorem check5 : Range 1123816505393 1128162499440 :=
  ticket 2113536 13 data5 1123816505393 1128162499440 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large032.bin" at 49152 depth 13
theorem check6 : Range 1128162499440 1132517036274 :=
  ticket 2113536 13 data6 1128162499440 1132517036274 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large032.bin" at 57344 depth 13
theorem check7 : Range 1132517036274 1136879631710 :=
  ticket 2113536 13 data7 1132517036274 1136879631710 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large032.bin" at 65536 depth 13
theorem check8 : Range 1136879631710 1141250866454 :=
  ticket 2113536 13 data8 1136879631710 1141250866454 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large032.bin" at 73728 depth 13
theorem check9 : Range 1141250866454 1145630253290 :=
  ticket 2113536 13 data9 1141250866454 1145630253290 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large032.bin" at 81920 depth 13
theorem check10 : Range 1145630253290 1150018374878 :=
  ticket 2113536 13 data10 1145630253290 1150018374878 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large032.bin" at 90112 depth 13
theorem check11 : Range 1150018374878 1154414742408 :=
  ticket 2113536 13 data11 1150018374878 1154414742408 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large032.bin" at 98304 depth 13
theorem check12 : Range 1154414742408 1158819401093 :=
  ticket 2113536 13 data12 1154414742408 1158819401093 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large032.bin" at 106496 depth 13
theorem check13 : Range 1158819401093 1163232396396 :=
  ticket 2113536 13 data13 1158819401093 1163232396396 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large032.bin" at 114688 depth 13
theorem check14 : Range 1163232396396 1167653772975 :=
  ticket 2113536 13 data14 1163232396396 1167653772975 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large032.bin" at 122880 depth 13
theorem check15 : Range 1167653772975 1172083576245 :=
  ticket 2113536 13 data15 1167653772975 1172083576245 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 1102212960204 1172083576245 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large032
end PrimeWindows
#print axioms PrimeWindows.Large032.covers
