import Factorial
namespace PrimeWindows
namespace Large021
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large021.bin" at 0 depth 13
theorem check0 : Range 475333057268 478161044906 :=
  ticket 2113536 13 data0 475333057268 478161044906 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large021.bin" at 8192 depth 13
theorem check1 : Range 478161044906 480997486661 :=
  ticket 2113536 13 data1 478161044906 480997486661 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large021.bin" at 16384 depth 13
theorem check2 : Range 480997486661 483842224194 :=
  ticket 2113536 13 data2 480997486661 483842224194 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large021.bin" at 24576 depth 13
theorem check3 : Range 483842224194 486695242394 :=
  ticket 2113536 13 data3 483842224194 486695242394 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large021.bin" at 32768 depth 13
theorem check4 : Range 486695242394 489556847991 :=
  ticket 2113536 13 data4 486695242394 489556847991 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large021.bin" at 40960 depth 13
theorem check5 : Range 489556847991 492426795936 :=
  ticket 2113536 13 data5 489556847991 492426795936 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large021.bin" at 49152 depth 13
theorem check6 : Range 492426795936 495304841474 :=
  ticket 2113536 13 data6 492426795936 495304841474 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large021.bin" at 57344 depth 13
theorem check7 : Range 495304841474 498191611409 :=
  ticket 2113536 13 data7 495304841474 498191611409 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large021.bin" at 65536 depth 13
theorem check8 : Range 498191611409 501086747333 :=
  ticket 2113536 13 data8 498191611409 501086747333 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large021.bin" at 73728 depth 13
theorem check9 : Range 501086747333 503990129873 :=
  ticket 2113536 13 data9 501086747333 503990129873 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large021.bin" at 81920 depth 13
theorem check10 : Range 503990129873 506902064730 :=
  ticket 2113536 13 data10 503990129873 506902064730 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large021.bin" at 90112 depth 13
theorem check11 : Range 506902064730 509822325009 :=
  ticket 2113536 13 data11 506902064730 509822325009 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large021.bin" at 98304 depth 13
theorem check12 : Range 509822325009 512750961185 :=
  ticket 2113536 13 data12 509822325009 512750961185 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large021.bin" at 106496 depth 13
theorem check13 : Range 512750961185 515688060215 :=
  ticket 2113536 13 data13 512750961185 515688060215 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large021.bin" at 114688 depth 13
theorem check14 : Range 515688060215 518633334828 :=
  ticket 2113536 13 data14 515688060215 518633334828 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large021.bin" at 122880 depth 13
theorem check15 : Range 518633334828 521587097819 :=
  ticket 2113536 13 data15 518633334828 521587097819 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 475333057268 521587097819 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large021
end PrimeWindows
#print axioms PrimeWindows.Large021.covers
