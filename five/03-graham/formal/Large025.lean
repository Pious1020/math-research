import Factorial
namespace PrimeWindows
namespace Large025
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large025.bin" at 0 depth 13
theorem check0 : Range 673230381816 676595007090 :=
  ticket 2113536 13 data0 673230381816 676595007090 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large025.bin" at 8192 depth 13
theorem check1 : Range 676595007090 679968277298 :=
  ticket 2113536 13 data1 676595007090 679968277298 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large025.bin" at 16384 depth 13
theorem check2 : Range 679968277298 683349762461 :=
  ticket 2113536 13 data2 679968277298 683349762461 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large025.bin" at 24576 depth 13
theorem check3 : Range 683349762461 686739433745 :=
  ticket 2113536 13 data3 683349762461 686739433745 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large025.bin" at 32768 depth 13
theorem check4 : Range 686739433745 690137845569 :=
  ticket 2113536 13 data4 686739433745 690137845569 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large025.bin" at 40960 depth 13
theorem check5 : Range 690137845569 693544667795 :=
  ticket 2113536 13 data5 690137845569 693544667795 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large025.bin" at 49152 depth 13
theorem check6 : Range 693544667795 696959501930 :=
  ticket 2113536 13 data6 693544667795 696959501930 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large025.bin" at 57344 depth 13
theorem check7 : Range 696959501930 700382915051 :=
  ticket 2113536 13 data7 696959501930 700382915051 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large025.bin" at 65536 depth 13
theorem check8 : Range 700382915051 703814616638 :=
  ticket 2113536 13 data8 700382915051 703814616638 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large025.bin" at 73728 depth 13
theorem check9 : Range 703814616638 707254731603 :=
  ticket 2113536 13 data9 703814616638 707254731603 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large025.bin" at 81920 depth 13
theorem check10 : Range 707254731603 710703494219 :=
  ticket 2113536 13 data10 707254731603 710703494219 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large025.bin" at 90112 depth 13
theorem check11 : Range 710703494219 714160533494 :=
  ticket 2113536 13 data11 710703494219 714160533494 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large025.bin" at 98304 depth 13
theorem check12 : Range 714160533494 717625811781 :=
  ticket 2113536 13 data12 714160533494 717625811781 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large025.bin" at 106496 depth 13
theorem check13 : Range 717625811781 721099447020 :=
  ticket 2113536 13 data13 717625811781 721099447020 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large025.bin" at 114688 depth 13
theorem check14 : Range 721099447020 724581559209 :=
  ticket 2113536 13 data14 721099447020 724581559209 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large025.bin" at 122880 depth 13
theorem check15 : Range 724581559209 728072263035 :=
  ticket 2113536 13 data15 724581559209 728072263035 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 673230381816 728072263035 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large025
end PrimeWindows
#print axioms PrimeWindows.Large025.covers
