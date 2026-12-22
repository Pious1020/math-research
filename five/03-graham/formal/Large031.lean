import Factorial
namespace PrimeWindows
namespace Large031
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large031.bin" at 0 depth 13
theorem check0 : Range 1034489164388 1038659202545 :=
  ticket 2113536 13 data0 1034489164388 1038659202545 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large031.bin" at 8192 depth 13
theorem check1 : Range 1038659202545 1042837207389 :=
  ticket 2113536 13 data1 1038659202545 1042837207389 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large031.bin" at 16384 depth 13
theorem check2 : Range 1042837207389 1047023744886 :=
  ticket 2113536 13 data2 1042837207389 1047023744886 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large031.bin" at 24576 depth 13
theorem check3 : Range 1047023744886 1051218876624 :=
  ticket 2113536 13 data3 1047023744886 1051218876624 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large031.bin" at 32768 depth 13
theorem check4 : Range 1051218876624 1055422145066 :=
  ticket 2113536 13 data4 1051218876624 1055422145066 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large031.bin" at 40960 depth 13
theorem check5 : Range 1055422145066 1059634113320 :=
  ticket 2113536 13 data5 1055422145066 1059634113320 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large031.bin" at 49152 depth 13
theorem check6 : Range 1059634113320 1063854329306 :=
  ticket 2113536 13 data6 1059634113320 1063854329306 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large031.bin" at 57344 depth 13
theorem check7 : Range 1063854329306 1068082840788 :=
  ticket 2113536 13 data7 1063854329306 1068082840788 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large031.bin" at 65536 depth 13
theorem check8 : Range 1068082840788 1072319706093 :=
  ticket 2113536 13 data8 1068082840788 1072319706093 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large031.bin" at 73728 depth 13
theorem check9 : Range 1072319706093 1076564977226 :=
  ticket 2113536 13 data9 1072319706093 1076564977226 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large031.bin" at 81920 depth 13
theorem check10 : Range 1076564977226 1080818707836 :=
  ticket 2113536 13 data10 1076564977226 1080818707836 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large031.bin" at 90112 depth 13
theorem check11 : Range 1080818707836 1085080951266 :=
  ticket 2113536 13 data11 1080818707836 1085080951266 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large031.bin" at 98304 depth 13
theorem check12 : Range 1085080951266 1089351238623 :=
  ticket 2113536 13 data12 1085080951266 1089351238623 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large031.bin" at 106496 depth 13
theorem check13 : Range 1089351238623 1093630141275 :=
  ticket 2113536 13 data13 1089351238623 1093630141275 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large031.bin" at 114688 depth 13
theorem check14 : Range 1093630141275 1097917190868 :=
  ticket 2113536 13 data14 1093630141275 1097917190868 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large031.bin" at 122880 depth 13
theorem check15 : Range 1097917190868 1102212960204 :=
  ticket 2113536 13 data15 1097917190868 1102212960204 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 1034489164388 1102212960204 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large031
end PrimeWindows
#print axioms PrimeWindows.Large031.covers
