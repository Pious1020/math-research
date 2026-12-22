import Factorial
namespace PrimeWindows
namespace Large008
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large008.bin" at 0 depth 13
theorem check0 : Range 69429659739 70513034654 :=
  ticket 2113536 13 data0 69429659739 70513034654 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large008.bin" at 8192 depth 13
theorem check1 : Range 70513034654 71604796638 :=
  ticket 2113536 13 data1 70513034654 71604796638 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large008.bin" at 16384 depth 13
theorem check2 : Range 71604796638 72704947935 :=
  ticket 2113536 13 data2 71604796638 72704947935 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large008.bin" at 24576 depth 13
theorem check3 : Range 72704947935 73813455245 :=
  ticket 2113536 13 data3 72704947935 73813455245 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large008.bin" at 32768 depth 13
theorem check4 : Range 73813455245 74930379890 :=
  ticket 2113536 13 data4 73813455245 74930379890 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large008.bin" at 40960 depth 13
theorem check5 : Range 74930379890 76055694759 :=
  ticket 2113536 13 data5 74930379890 76055694759 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large008.bin" at 49152 depth 13
theorem check6 : Range 76055694759 77189397443 :=
  ticket 2113536 13 data6 76055694759 77189397443 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large008.bin" at 57344 depth 13
theorem check7 : Range 77189397443 78331367178 :=
  ticket 2113536 13 data7 77189397443 78331367178 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large008.bin" at 65536 depth 13
theorem check8 : Range 78331367178 79481844675 :=
  ticket 2113536 13 data8 78331367178 79481844675 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large008.bin" at 73728 depth 13
theorem check9 : Range 79481844675 80640709608 :=
  ticket 2113536 13 data9 79481844675 80640709608 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large008.bin" at 81920 depth 13
theorem check10 : Range 80640709608 81807961101 :=
  ticket 2113536 13 data10 80640709608 81807961101 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large008.bin" at 90112 depth 13
theorem check11 : Range 81807961101 82983591315 :=
  ticket 2113536 13 data11 81807961101 82983591315 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large008.bin" at 98304 depth 13
theorem check12 : Range 82983591315 84167618535 :=
  ticket 2113536 13 data12 82983591315 84167618535 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large008.bin" at 106496 depth 13
theorem check13 : Range 84167618535 85360033749 :=
  ticket 2113536 13 data13 84167618535 85360033749 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large008.bin" at 114688 depth 13
theorem check14 : Range 85360033749 86560839281 :=
  ticket 2113536 13 data14 85360033749 86560839281 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large008.bin" at 122880 depth 13
theorem check15 : Range 86560839281 87769888649 :=
  ticket 2113536 13 data15 86560839281 87769888649 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 69429659739 87769888649 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large008
end PrimeWindows
#print axioms PrimeWindows.Large008.covers
