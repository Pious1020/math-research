import Factorial
namespace PrimeWindows
namespace Large042
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large042.bin" at 0 depth 13
theorem check0 : Range 1897538011005 1903183956465 :=
  ticket 2113536 13 data0 1897538011005 1903183956465 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large042.bin" at 8192 depth 13
theorem check1 : Range 1903183956465 1908837494276 :=
  ticket 2113536 13 data1 1903183956465 1908837494276 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large042.bin" at 16384 depth 13
theorem check2 : Range 1908837494276 1914500574870 :=
  ticket 2113536 13 data2 1908837494276 1914500574870 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large042.bin" at 24576 depth 13
theorem check3 : Range 1914500574870 1920171965241 :=
  ticket 2113536 13 data3 1914500574870 1920171965241 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large042.bin" at 32768 depth 13
theorem check4 : Range 1920171965241 1925851437710 :=
  ticket 2113536 13 data4 1920171965241 1925851437710 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large042.bin" at 40960 depth 13
theorem check5 : Range 1925851437710 1931539473206 :=
  ticket 2113536 13 data5 1925851437710 1931539473206 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large042.bin" at 49152 depth 13
theorem check6 : Range 1931539473206 1937235887115 :=
  ticket 2113536 13 data6 1931539473206 1937235887115 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large042.bin" at 57344 depth 13
theorem check7 : Range 1937235887115 1942940436905 :=
  ticket 2113536 13 data7 1937235887115 1942940436905 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large042.bin" at 65536 depth 13
theorem check8 : Range 1942940436905 1948653692754 :=
  ticket 2113536 13 data8 1942940436905 1948653692754 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large042.bin" at 73728 depth 13
theorem check9 : Range 1948653692754 1954375391298 :=
  ticket 2113536 13 data9 1948653692754 1954375391298 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large042.bin" at 81920 depth 13
theorem check10 : Range 1954375391298 1960105543479 :=
  ticket 2113536 13 data10 1954375391298 1960105543479 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large042.bin" at 90112 depth 13
theorem check11 : Range 1960105543479 1965843579986 :=
  ticket 2113536 13 data11 1960105543479 1965843579986 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large042.bin" at 98304 depth 13
theorem check12 : Range 1965843579986 1971590120694 :=
  ticket 2113536 13 data12 1965843579986 1971590120694 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large042.bin" at 106496 depth 13
theorem check13 : Range 1971590120694 1977344986586 :=
  ticket 2113536 13 data13 1971590120694 1977344986586 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large042.bin" at 114688 depth 13
theorem check14 : Range 1977344986586 1983108755168 :=
  ticket 2113536 13 data14 1977344986586 1983108755168 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large042.bin" at 122880 depth 13
theorem check15 : Range 1983108755168 1988880394050 :=
  ticket 2113536 13 data15 1983108755168 1988880394050 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 1897538011005 1988880394050 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large042
end PrimeWindows
#print axioms PrimeWindows.Large042.covers
