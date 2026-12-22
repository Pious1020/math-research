import Factorial
namespace PrimeWindows
namespace Large018
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large018.bin" at 0 depth 13
theorem check0 : Range 349455197681 351880603281 :=
  ticket 2113536 13 data0 349455197681 351880603281 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large018.bin" at 8192 depth 13
theorem check1 : Range 351880603281 354314423783 :=
  ticket 2113536 13 data1 351880603281 354314423783 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large018.bin" at 16384 depth 13
theorem check2 : Range 354314423783 356756506521 :=
  ticket 2113536 13 data2 354314423783 356756506521 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large018.bin" at 24576 depth 13
theorem check3 : Range 356756506521 359207101871 :=
  ticket 2113536 13 data3 356756506521 359207101871 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large018.bin" at 32768 depth 13
theorem check4 : Range 359207101871 361666052766 :=
  ticket 2113536 13 data4 359207101871 361666052766 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large018.bin" at 40960 depth 13
theorem check5 : Range 361666052766 364133426069 :=
  ticket 2113536 13 data5 361666052766 364133426069 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large018.bin" at 49152 depth 13
theorem check6 : Range 364133426069 366609122915 :=
  ticket 2113536 13 data6 364133426069 366609122915 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large018.bin" at 57344 depth 13
theorem check7 : Range 366609122915 369093044088 :=
  ticket 2113536 13 data7 366609122915 369093044088 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large018.bin" at 65536 depth 13
theorem check8 : Range 369093044088 371585579808 :=
  ticket 2113536 13 data8 369093044088 371585579808 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large018.bin" at 73728 depth 13
theorem check9 : Range 371585579808 374086266374 :=
  ticket 2113536 13 data9 371585579808 374086266374 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large018.bin" at 81920 depth 13
theorem check10 : Range 374086266374 376595579039 :=
  ticket 2113536 13 data10 374086266374 376595579039 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large018.bin" at 90112 depth 13
theorem check11 : Range 376595579039 379113166935 :=
  ticket 2113536 13 data11 376595579039 379113166935 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large018.bin" at 98304 depth 13
theorem check12 : Range 379113166935 381639096999 :=
  ticket 2113536 13 data12 379113166935 381639096999 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large018.bin" at 106496 depth 13
theorem check13 : Range 381639096999 384173574096 :=
  ticket 2113536 13 data13 381639096999 384173574096 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large018.bin" at 114688 depth 13
theorem check14 : Range 384173574096 386716346214 :=
  ticket 2113536 13 data14 384173574096 386716346214 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large018.bin" at 122880 depth 13
theorem check15 : Range 386716346214 389267597436 :=
  ticket 2113536 13 data15 386716346214 389267597436 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 349455197681 389267597436 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large018
end PrimeWindows
#print axioms PrimeWindows.Large018.covers
