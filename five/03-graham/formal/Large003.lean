import Factorial
namespace PrimeWindows
namespace Large003
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large003.bin" at 0 depth 13
theorem check0 : Range 9935895321 10348286589 :=
  ticket 2113536 13 data0 9935895321 10348286589 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large003.bin" at 8192 depth 13
theorem check1 : Range 10348286589 10769063018 :=
  ticket 2113536 13 data1 10348286589 10769063018 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large003.bin" at 16384 depth 13
theorem check2 : Range 10769063018 11198228480 :=
  ticket 2113536 13 data2 10769063018 11198228480 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large003.bin" at 24576 depth 13
theorem check3 : Range 11198228480 11635778453 :=
  ticket 2113536 13 data3 11198228480 11635778453 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large003.bin" at 32768 depth 13
theorem check4 : Range 11635778453 12081716298 :=
  ticket 2113536 13 data4 11635778453 12081716298 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large003.bin" at 40960 depth 13
theorem check5 : Range 12081716298 12536041631 :=
  ticket 2113536 13 data5 12081716298 12536041631 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large003.bin" at 49152 depth 13
theorem check6 : Range 12536041631 12998753283 :=
  ticket 2113536 13 data6 12536041631 12998753283 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large003.bin" at 57344 depth 13
theorem check7 : Range 12998753283 13469845554 :=
  ticket 2113536 13 data7 12998753283 13469845554 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large003.bin" at 65536 depth 13
theorem check8 : Range 13469845554 13949331788 :=
  ticket 2113536 13 data8 13469845554 13949331788 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large003.bin" at 73728 depth 13
theorem check9 : Range 13949331788 14437204035 :=
  ticket 2113536 13 data9 13949331788 14437204035 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large003.bin" at 81920 depth 13
theorem check10 : Range 14437204035 14933464530 :=
  ticket 2113536 13 data10 14437204035 14933464530 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large003.bin" at 90112 depth 13
theorem check11 : Range 14933464530 15438111206 :=
  ticket 2113536 13 data11 14933464530 15438111206 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large003.bin" at 98304 depth 13
theorem check12 : Range 15438111206 15951144600 :=
  ticket 2113536 13 data12 15438111206 15951144600 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large003.bin" at 106496 depth 13
theorem check13 : Range 15951144600 16472564786 :=
  ticket 2113536 13 data13 15951144600 16472564786 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large003.bin" at 114688 depth 13
theorem check14 : Range 16472564786 17002371495 :=
  ticket 2113536 13 data14 16472564786 17002371495 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large003.bin" at 122880 depth 13
theorem check15 : Range 17002371495 17540565615 :=
  ticket 2113536 13 data15 17002371495 17540565615 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 9935895321 17540565615 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large003
end PrimeWindows
#print axioms PrimeWindows.Large003.covers
