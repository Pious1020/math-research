import Factorial
namespace PrimeWindows
namespace Large034
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large034.bin" at 0 depth 13
theorem check0 : Range 1244102457161 1248675037250 :=
  ticket 2113536 13 data0 1244102457161 1248675037250 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large034.bin" at 8192 depth 13
theorem check1 : Range 1248675037250 1253255530151 :=
  ticket 2113536 13 data1 1248675037250 1253255530151 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large034.bin" at 16384 depth 13
theorem check2 : Range 1253255530151 1257844648751 :=
  ticket 2113536 13 data2 1253255530151 1257844648751 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large034.bin" at 24576 depth 13
theorem check3 : Range 1257844648751 1262442528723 :=
  ticket 2113536 13 data3 1257844648751 1262442528723 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large034.bin" at 32768 depth 13
theorem check4 : Range 1262442528723 1267048647101 :=
  ticket 2113536 13 data4 1262442528723 1267048647101 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large034.bin" at 40960 depth 13
theorem check5 : Range 1267048647101 1271663041586 :=
  ticket 2113536 13 data5 1267048647101 1271663041586 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large034.bin" at 49152 depth 13
theorem check6 : Range 1271663041586 1276285751781 :=
  ticket 2113536 13 data6 1271663041586 1276285751781 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large034.bin" at 57344 depth 13
theorem check7 : Range 1276285751781 1280916811496 :=
  ticket 2113536 13 data7 1276285751781 1280916811496 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large034.bin" at 65536 depth 13
theorem check8 : Range 1280916811496 1285556260119 :=
  ticket 2113536 13 data8 1280916811496 1285556260119 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large034.bin" at 73728 depth 13
theorem check9 : Range 1285556260119 1290204137165 :=
  ticket 2113536 13 data9 1285556260119 1290204137165 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large034.bin" at 81920 depth 13
theorem check10 : Range 1290204137165 1294860476478 :=
  ticket 2113536 13 data10 1290204137165 1294860476478 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large034.bin" at 90112 depth 13
theorem check11 : Range 1294860476478 1299525315573 :=
  ticket 2113536 13 data11 1294860476478 1299525315573 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large034.bin" at 98304 depth 13
theorem check12 : Range 1299525315573 1304198694251 :=
  ticket 2113536 13 data12 1299525315573 1304198694251 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large034.bin" at 106496 depth 13
theorem check13 : Range 1304198694251 1308880075416 :=
  ticket 2113536 13 data13 1304198694251 1308880075416 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large034.bin" at 114688 depth 13
theorem check14 : Range 1308880075416 1313570069435 :=
  ticket 2113536 13 data14 1308880075416 1313570069435 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large034.bin" at 122880 depth 13
theorem check15 : Range 1313570069435 1318267938419 :=
  ticket 2113536 13 data15 1313570069435 1318267938419 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 1244102457161 1318267938419 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large034
end PrimeWindows
#print axioms PrimeWindows.Large034.covers
