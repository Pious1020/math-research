import Factorial
namespace PrimeWindows
namespace Large012
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large012.bin" at 0 depth 13
theorem check0 : Range 155673646629 157293680178 :=
  ticket 2113536 13 data0 155673646629 157293680178 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large012.bin" at 8192 depth 13
theorem check1 : Range 157293680178 158922259110 :=
  ticket 2113536 13 data1 157293680178 158922259110 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large012.bin" at 16384 depth 13
theorem check2 : Range 158922259110 160559079143 :=
  ticket 2113536 13 data2 158922259110 160559079143 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large012.bin" at 24576 depth 13
theorem check3 : Range 160559079143 162204433626 :=
  ticket 2113536 13 data3 160559079143 162204433626 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large012.bin" at 32768 depth 13
theorem check4 : Range 162204433626 163858176903 :=
  ticket 2113536 13 data4 162204433626 163858176903 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large012.bin" at 40960 depth 13
theorem check5 : Range 163858176903 165520223631 :=
  ticket 2113536 13 data5 163858176903 165520223631 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large012.bin" at 49152 depth 13
theorem check6 : Range 165520223631 167190742418 :=
  ticket 2113536 13 data6 165520223631 167190742418 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large012.bin" at 57344 depth 13
theorem check7 : Range 167190742418 168869648831 :=
  ticket 2113536 13 data7 167190742418 168869648831 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large012.bin" at 65536 depth 13
theorem check8 : Range 168869648831 170556816596 :=
  ticket 2113536 13 data8 168869648831 170556816596 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large012.bin" at 73728 depth 13
theorem check9 : Range 170556816596 172252498403 :=
  ticket 2113536 13 data9 170556816596 172252498403 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large012.bin" at 81920 depth 13
theorem check10 : Range 172252498403 173956555794 :=
  ticket 2113536 13 data10 172252498403 173956555794 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large012.bin" at 90112 depth 13
theorem check11 : Range 173956555794 175669016508 :=
  ticket 2113536 13 data11 173956555794 175669016508 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large012.bin" at 98304 depth 13
theorem check12 : Range 175669016508 177389864400 :=
  ticket 2113536 13 data12 175669016508 177389864400 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large012.bin" at 106496 depth 13
theorem check13 : Range 177389864400 179119005503 :=
  ticket 2113536 13 data13 177389864400 179119005503 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large012.bin" at 114688 depth 13
theorem check14 : Range 179119005503 180856627419 :=
  ticket 2113536 13 data14 179119005503 180856627419 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large012.bin" at 122880 depth 13
theorem check15 : Range 180856627419 182602567991 :=
  ticket 2113536 13 data15 180856627419 182602567991 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 155673646629 182602567991 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large012
end PrimeWindows
#print axioms PrimeWindows.Large012.covers
