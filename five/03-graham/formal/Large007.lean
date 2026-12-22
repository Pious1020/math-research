import Factorial
namespace PrimeWindows
namespace Large007
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large007.bin" at 0 depth 13
theorem check0 : Range 53236716950 54185889219 :=
  ticket 2113536 13 data0 53236716950 54185889219 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large007.bin" at 8192 depth 13
theorem check1 : Range 54185889219 55143448451 :=
  ticket 2113536 13 data1 54185889219 55143448451 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large007.bin" at 16384 depth 13
theorem check2 : Range 55143448451 56109395640 :=
  ticket 2113536 13 data2 55143448451 56109395640 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large007.bin" at 24576 depth 13
theorem check3 : Range 56109395640 57083652621 :=
  ticket 2113536 13 data3 56109395640 57083652621 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large007.bin" at 32768 depth 13
theorem check4 : Range 57083652621 58066376720 :=
  ticket 2113536 13 data4 57083652621 58066376720 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large007.bin" at 40960 depth 13
theorem check5 : Range 58066376720 59057488299 :=
  ticket 2113536 13 data5 58066376720 59057488299 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large007.bin" at 49152 depth 13
theorem check6 : Range 59057488299 60056985953 :=
  ticket 2113536 13 data6 59057488299 60056985953 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large007.bin" at 57344 depth 13
theorem check7 : Range 60056985953 61064821881 :=
  ticket 2113536 13 data7 60056985953 61064821881 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large007.bin" at 65536 depth 13
theorem check8 : Range 61064821881 62081096144 :=
  ticket 2113536 13 data8 61064821881 62081096144 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large007.bin" at 73728 depth 13
theorem check9 : Range 62081096144 63105759969 :=
  ticket 2113536 13 data9 62081096144 63105759969 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large007.bin" at 81920 depth 13
theorem check10 : Range 63105759969 64138810029 :=
  ticket 2113536 13 data10 63105759969 64138810029 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large007.bin" at 90112 depth 13
theorem check11 : Range 64138810029 65180155739 :=
  ticket 2113536 13 data11 64138810029 65180155739 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large007.bin" at 98304 depth 13
theorem check12 : Range 65180155739 66229980599 :=
  ticket 2113536 13 data12 65180155739 66229980599 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large007.bin" at 106496 depth 13
theorem check13 : Range 66229980599 67288192979 :=
  ticket 2113536 13 data13 66229980599 67288192979 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large007.bin" at 114688 depth 13
theorem check14 : Range 67288192979 68354791530 :=
  ticket 2113536 13 data14 67288192979 68354791530 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large007.bin" at 122880 depth 13
theorem check15 : Range 68354791530 69429659739 :=
  ticket 2113536 13 data15 68354791530 69429659739 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 53236716950 69429659739 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large007
end PrimeWindows
#print axioms PrimeWindows.Large007.covers
