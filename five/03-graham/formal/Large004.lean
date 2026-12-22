import Factorial
namespace PrimeWindows
namespace Large004
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large004.bin" at 0 depth 13
theorem check0 : Range 17540565615 18087146924 :=
  ticket 2113536 13 data0 17540565615 18087146924 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large004.bin" at 8192 depth 13
theorem check1 : Range 18087146924 18642117450 :=
  ticket 2113536 13 data1 18087146924 18642117450 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large004.bin" at 16384 depth 13
theorem check2 : Range 18642117450 19205472743 :=
  ticket 2113536 13 data2 18642117450 19205472743 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large004.bin" at 24576 depth 13
theorem check3 : Range 19205472743 19777215203 :=
  ticket 2113536 13 data3 19205472743 19777215203 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large004.bin" at 32768 depth 13
theorem check4 : Range 19777215203 20357345055 :=
  ticket 2113536 13 data4 19777215203 20357345055 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large004.bin" at 40960 depth 13
theorem check5 : Range 20357345055 20945861483 :=
  ticket 2113536 13 data5 20357345055 20945861483 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large004.bin" at 49152 depth 13
theorem check6 : Range 20945861483 21542767584 :=
  ticket 2113536 13 data6 20945861483 21542767584 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large004.bin" at 57344 depth 13
theorem check7 : Range 21542767584 22147987755 :=
  ticket 2113536 13 data7 21542767584 22147987755 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large004.bin" at 65536 depth 13
theorem check8 : Range 22147987755 22761664916 :=
  ticket 2113536 13 data8 22147987755 22761664916 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large004.bin" at 73728 depth 13
theorem check9 : Range 22761664916 23383731828 :=
  ticket 2113536 13 data9 22761664916 23383731828 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large004.bin" at 81920 depth 13
theorem check10 : Range 23383731828 24014184489 :=
  ticket 2113536 13 data10 23383731828 24014184489 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large004.bin" at 90112 depth 13
theorem check11 : Range 24014184489 24653025101 :=
  ticket 2113536 13 data11 24014184489 24653025101 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large004.bin" at 98304 depth 13
theorem check12 : Range 24653025101 25300251948 :=
  ticket 2113536 13 data12 24653025101 25300251948 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large004.bin" at 106496 depth 13
theorem check13 : Range 25300251948 25955865836 :=
  ticket 2113536 13 data13 25300251948 25955865836 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large004.bin" at 114688 depth 13
theorem check14 : Range 25955865836 26619828894 :=
  ticket 2113536 13 data14 25955865836 26619828894 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large004.bin" at 122880 depth 13
theorem check15 : Range 26619828894 27292219869 :=
  ticket 2113536 13 data15 26619828894 27292219869 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 17540565615 27292219869 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large004
end PrimeWindows
#print axioms PrimeWindows.Large004.covers
