import Factorial
namespace PrimeWindows
namespace Large033
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large033.bin" at 0 depth 13
theorem check0 : Range 1172083576245 1176521854226 :=
  ticket 2113536 13 data0 1172083576245 1176521854226 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large033.bin" at 8192 depth 13
theorem check1 : Range 1176521854226 1180968646811 :=
  ticket 2113536 13 data1 1176521854226 1180968646811 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large033.bin" at 16384 depth 13
theorem check2 : Range 1180968646811 1185423458610 :=
  ticket 2113536 13 data2 1180968646811 1185423458610 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large033.bin" at 24576 depth 13
theorem check3 : Range 1185423458610 1189886877131 :=
  ticket 2113536 13 data3 1185423458610 1189886877131 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large033.bin" at 32768 depth 13
theorem check4 : Range 1189886877131 1194358943499 :=
  ticket 2113536 13 data4 1189886877131 1194358943499 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large033.bin" at 40960 depth 13
theorem check5 : Range 1194358943499 1198839158480 :=
  ticket 2113536 13 data5 1194358943499 1198839158480 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large033.bin" at 49152 depth 13
theorem check6 : Range 1198839158480 1203327563684 :=
  ticket 2113536 13 data6 1198839158480 1203327563684 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large033.bin" at 57344 depth 13
theorem check7 : Range 1203327563684 1207824749129 :=
  ticket 2113536 13 data7 1203327563684 1207824749129 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large033.bin" at 65536 depth 13
theorem check8 : Range 1207824749129 1212330204399 :=
  ticket 2113536 13 data8 1207824749129 1212330204399 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large033.bin" at 73728 depth 13
theorem check9 : Range 1212330204399 1216843980758 :=
  ticket 2113536 13 data9 1212330204399 1216843980758 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large033.bin" at 81920 depth 13
theorem check10 : Range 1216843980758 1221366113300 :=
  ticket 2113536 13 data10 1216843980758 1221366113300 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large033.bin" at 90112 depth 13
theorem check11 : Range 1221366113300 1225896641466 :=
  ticket 2113536 13 data11 1221366113300 1225896641466 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large033.bin" at 98304 depth 13
theorem check12 : Range 1225896641466 1230435613545 :=
  ticket 2113536 13 data12 1225896641466 1230435613545 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large033.bin" at 106496 depth 13
theorem check13 : Range 1230435613545 1234983062586 :=
  ticket 2113536 13 data13 1230435613545 1234983062586 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large033.bin" at 114688 depth 13
theorem check14 : Range 1234983062586 1239538477568 :=
  ticket 2113536 13 data14 1234983062586 1239538477568 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large033.bin" at 122880 depth 13
theorem check15 : Range 1239538477568 1244102457161 :=
  ticket 2113536 13 data15 1239538477568 1244102457161 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 1172083576245 1244102457161 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large033
end PrimeWindows
#print axioms PrimeWindows.Large033.covers
