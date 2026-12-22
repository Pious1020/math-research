import Factorial
namespace PrimeWindows
namespace Large028
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large028.bin" at 0 depth 13
theorem check0 : Range 844198363028 847965552114 :=
  ticket 2113536 13 data0 844198363028 847965552114 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large028.bin" at 8192 depth 13
theorem check1 : Range 847965552114 851741041044 :=
  ticket 2113536 13 data1 847965552114 851741041044 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large028.bin" at 16384 depth 13
theorem check2 : Range 851741041044 855524917605 :=
  ticket 2113536 13 data2 851741041044 855524917605 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large028.bin" at 24576 depth 13
theorem check3 : Range 855524917605 859317266271 :=
  ticket 2113536 13 data3 855524917605 859317266271 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large028.bin" at 32768 depth 13
theorem check4 : Range 859317266271 863118169898 :=
  ticket 2113536 13 data4 859317266271 863118169898 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large028.bin" at 40960 depth 13
theorem check5 : Range 863118169898 866927614370 :=
  ticket 2113536 13 data5 863118169898 866927614370 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large028.bin" at 49152 depth 13
theorem check6 : Range 866927614370 870745080794 :=
  ticket 2113536 13 data6 866927614370 870745080794 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large028.bin" at 57344 depth 13
theorem check7 : Range 870745080794 874571267724 :=
  ticket 2113536 13 data7 870745080794 874571267724 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large028.bin" at 65536 depth 13
theorem check8 : Range 874571267724 878405793860 :=
  ticket 2113536 13 data8 874571267724 878405793860 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large028.bin" at 73728 depth 13
theorem check9 : Range 878405793860 882248736866 :=
  ticket 2113536 13 data9 878405793860 882248736866 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large028.bin" at 81920 depth 13
theorem check10 : Range 882248736866 886099708638 :=
  ticket 2113536 13 data10 882248736866 886099708638 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large028.bin" at 90112 depth 13
theorem check11 : Range 886099708638 889959253400 :=
  ticket 2113536 13 data11 886099708638 889959253400 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large028.bin" at 98304 depth 13
theorem check12 : Range 889959253400 893826979161 :=
  ticket 2113536 13 data12 889959253400 893826979161 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large028.bin" at 106496 depth 13
theorem check13 : Range 893826979161 897703436354 :=
  ticket 2113536 13 data13 893826979161 897703436354 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large028.bin" at 114688 depth 13
theorem check14 : Range 897703436354 901588371908 :=
  ticket 2113536 13 data14 897703436354 901588371908 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large028.bin" at 122880 depth 13
theorem check15 : Range 901588371908 905481551970 :=
  ticket 2113536 13 data15 901588371908 905481551970 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 844198363028 905481551970 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large028
end PrimeWindows
#print axioms PrimeWindows.Large028.covers
