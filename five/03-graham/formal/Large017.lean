import Factorial
namespace PrimeWindows
namespace Large017
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large017.bin" at 0 depth 13
theorem check0 : Range 311790258443 314081327649 :=
  ticket 2113536 13 data0 311790258443 314081327649 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large017.bin" at 8192 depth 13
theorem check1 : Range 314081327649 316380940541 :=
  ticket 2113536 13 data1 314081327649 316380940541 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large017.bin" at 16384 depth 13
theorem check2 : Range 316380940541 318688839446 :=
  ticket 2113536 13 data2 316380940541 318688839446 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large017.bin" at 24576 depth 13
theorem check3 : Range 318688839446 321004961393 :=
  ticket 2113536 13 data3 318688839446 321004961393 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large017.bin" at 32768 depth 13
theorem check4 : Range 321004961393 323329735860 :=
  ticket 2113536 13 data4 321004961393 323329735860 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large017.bin" at 40960 depth 13
theorem check5 : Range 323329735860 325662787388 :=
  ticket 2113536 13 data5 323329735860 325662787388 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large017.bin" at 49152 depth 13
theorem check6 : Range 325662787388 328004339220 :=
  ticket 2113536 13 data6 325662787388 328004339220 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large017.bin" at 57344 depth 13
theorem check7 : Range 328004339220 330354051711 :=
  ticket 2113536 13 data7 328004339220 330354051711 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large017.bin" at 65536 depth 13
theorem check8 : Range 330354051711 332712378573 :=
  ticket 2113536 13 data8 330354051711 332712378573 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large017.bin" at 73728 depth 13
theorem check9 : Range 332712378573 335079039383 :=
  ticket 2113536 13 data9 332712378573 335079039383 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large017.bin" at 81920 depth 13
theorem check10 : Range 335079039383 337454143209 :=
  ticket 2113536 13 data10 335079039383 337454143209 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large017.bin" at 90112 depth 13
theorem check11 : Range 337454143209 339837442586 :=
  ticket 2113536 13 data11 337454143209 339837442586 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large017.bin" at 98304 depth 13
theorem check12 : Range 339837442586 342229321671 :=
  ticket 2113536 13 data12 339837442586 342229321671 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large017.bin" at 106496 depth 13
theorem check13 : Range 342229321671 344629514574 :=
  ticket 2113536 13 data13 342229321671 344629514574 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large017.bin" at 114688 depth 13
theorem check14 : Range 344629514574 347038154654 :=
  ticket 2113536 13 data14 344629514574 347038154654 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large017.bin" at 122880 depth 13
theorem check15 : Range 347038154654 349455197681 :=
  ticket 2113536 13 data15 347038154654 349455197681 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 311790258443 349455197681 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large017
end PrimeWindows
#print axioms PrimeWindows.Large017.covers
