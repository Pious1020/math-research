import Factorial
namespace PrimeWindows
namespace Large026
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large026.bin" at 0 depth 13
theorem check0 : Range 728072263035 731570927649 :=
  ticket 2113536 13 data0 728072263035 731570927649 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large026.bin" at 8192 depth 13
theorem check1 : Range 731570927649 735078306963 :=
  ticket 2113536 13 data1 731570927649 735078306963 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large026.bin" at 16384 depth 13
theorem check2 : Range 735078306963 738594081605 :=
  ticket 2113536 13 data2 735078306963 738594081605 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large026.bin" at 24576 depth 13
theorem check3 : Range 738594081605 742117943054 :=
  ticket 2113536 13 data3 738594081605 742117943054 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large026.bin" at 32768 depth 13
theorem check4 : Range 742117943054 745650583946 :=
  ticket 2113536 13 data4 742117943054 745650583946 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large026.bin" at 40960 depth 13
theorem check5 : Range 745650583946 749191453710 :=
  ticket 2113536 13 data5 745650583946 749191453710 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large026.bin" at 49152 depth 13
theorem check6 : Range 749191453710 752740631880 :=
  ticket 2113536 13 data6 749191453710 752740631880 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large026.bin" at 57344 depth 13
theorem check7 : Range 752740631880 756298220388 :=
  ticket 2113536 13 data7 752740631880 756298220388 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large026.bin" at 65536 depth 13
theorem check8 : Range 756298220388 759864330044 :=
  ticket 2113536 13 data8 756298220388 759864330044 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large026.bin" at 73728 depth 13
theorem check9 : Range 759864330044 763438634756 :=
  ticket 2113536 13 data9 759864330044 763438634756 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large026.bin" at 81920 depth 13
theorem check10 : Range 763438634756 767021601953 :=
  ticket 2113536 13 data10 763438634756 767021601953 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large026.bin" at 90112 depth 13
theorem check11 : Range 767021601953 770612593113 :=
  ticket 2113536 13 data11 767021601953 770612593113 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large026.bin" at 98304 depth 13
theorem check12 : Range 770612593113 774211984008 :=
  ticket 2113536 13 data12 770612593113 774211984008 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large026.bin" at 106496 depth 13
theorem check13 : Range 774211984008 777819883310 :=
  ticket 2113536 13 data13 774211984008 777819883310 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large026.bin" at 114688 depth 13
theorem check14 : Range 777819883310 781436390280 :=
  ticket 2113536 13 data14 777819883310 781436390280 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large026.bin" at 122880 depth 13
theorem check15 : Range 781436390280 785061167043 :=
  ticket 2113536 13 data15 781436390280 785061167043 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 728072263035 785061167043 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large026
end PrimeWindows
#print axioms PrimeWindows.Large026.covers
