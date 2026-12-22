import Factorial
namespace PrimeWindows
namespace Large040
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large040.bin" at 0 depth 13
theorem check0 : Range 1721299675856 1726677321794 :=
  ticket 2113536 13 data0 1721299675856 1726677321794 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large040.bin" at 8192 depth 13
theorem check1 : Range 1726677321794 1732063217145 :=
  ticket 2113536 13 data1 1726677321794 1732063217145 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large040.bin" at 16384 depth 13
theorem check2 : Range 1732063217145 1737457325634 :=
  ticket 2113536 13 data2 1732063217145 1737457325634 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large040.bin" at 24576 depth 13
theorem check3 : Range 1737457325634 1742860329329 :=
  ticket 2113536 13 data3 1737457325634 1742860329329 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large040.bin" at 32768 depth 13
theorem check4 : Range 1742860329329 1748271214613 :=
  ticket 2113536 13 data4 1742860329329 1748271214613 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large040.bin" at 40960 depth 13
theorem check5 : Range 1748271214613 1753690656456 :=
  ticket 2113536 13 data5 1748271214613 1753690656456 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large040.bin" at 49152 depth 13
theorem check6 : Range 1753690656456 1759118411750 :=
  ticket 2113536 13 data6 1753690656456 1759118411750 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large040.bin" at 57344 depth 13
theorem check7 : Range 1759118411750 1764554500821 :=
  ticket 2113536 13 data7 1759118411750 1764554500821 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large040.bin" at 65536 depth 13
theorem check8 : Range 1764554500821 1769998303383 :=
  ticket 2113536 13 data8 1764554500821 1769998303383 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large040.bin" at 73728 depth 13
theorem check9 : Range 1769998303383 1775451124314 :=
  ticket 2113536 13 data9 1769998303383 1775451124314 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large040.bin" at 81920 depth 13
theorem check10 : Range 1775451124314 1780912359785 :=
  ticket 2113536 13 data10 1775451124314 1780912359785 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large040.bin" at 90112 depth 13
theorem check11 : Range 1780912359785 1786382023928 :=
  ticket 2113536 13 data11 1780912359785 1786382023928 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large040.bin" at 98304 depth 13
theorem check12 : Range 1786382023928 1791859724940 :=
  ticket 2113536 13 data12 1786382023928 1791859724940 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large040.bin" at 106496 depth 13
theorem check13 : Range 1791859724940 1797346417875 :=
  ticket 2113536 13 data13 1791859724940 1797346417875 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large040.bin" at 114688 depth 13
theorem check14 : Range 1797346417875 1802841617861 :=
  ticket 2113536 13 data14 1797346417875 1802841617861 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large040.bin" at 122880 depth 13
theorem check15 : Range 1802841617861 1808344786863 :=
  ticket 2113536 13 data15 1802841617861 1808344786863 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 1721299675856 1808344786863 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large040
end PrimeWindows
#print axioms PrimeWindows.Large040.covers
