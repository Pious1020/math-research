import Factorial
namespace PrimeWindows
namespace Large011
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large011.bin" at 0 depth 13
theorem check0 : Range 130891915320 132377903460 :=
  ticket 2113536 13 data0 130891915320 132377903460 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large011.bin" at 8192 depth 13
theorem check1 : Range 132377903460 133872278579 :=
  ticket 2113536 13 data1 132377903460 133872278579 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large011.bin" at 16384 depth 13
theorem check2 : Range 133872278579 135374987019 :=
  ticket 2113536 13 data2 133872278579 135374987019 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large011.bin" at 24576 depth 13
theorem check3 : Range 135374987019 136886140481 :=
  ticket 2113536 13 data3 135374987019 136886140481 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large011.bin" at 32768 depth 13
theorem check4 : Range 136886140481 138405679763 :=
  ticket 2113536 13 data4 136886140481 138405679763 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large011.bin" at 40960 depth 13
theorem check5 : Range 138405679763 139933422984 :=
  ticket 2113536 13 data5 138405679763 139933422984 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large011.bin" at 49152 depth 13
theorem check6 : Range 139933422984 141469737213 :=
  ticket 2113536 13 data6 139933422984 141469737213 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large011.bin" at 57344 depth 13
theorem check7 : Range 141469737213 143014438580 :=
  ticket 2113536 13 data7 141469737213 143014438580 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large011.bin" at 65536 depth 13
theorem check8 : Range 143014438580 144567358353 :=
  ticket 2113536 13 data8 143014438580 144567358353 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large011.bin" at 73728 depth 13
theorem check9 : Range 144567358353 146128836459 :=
  ticket 2113536 13 data9 144567358353 146128836459 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large011.bin" at 81920 depth 13
theorem check10 : Range 146128836459 147698626985 :=
  ticket 2113536 13 data10 146128836459 147698626985 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large011.bin" at 90112 depth 13
theorem check11 : Range 147698626985 149276880446 :=
  ticket 2113536 13 data11 147698626985 149276880446 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large011.bin" at 98304 depth 13
theorem check12 : Range 149276880446 150863522184 :=
  ticket 2113536 13 data12 149276880446 150863522184 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large011.bin" at 106496 depth 13
theorem check13 : Range 150863522184 152458423671 :=
  ticket 2113536 13 data13 150863522184 152458423671 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large011.bin" at 114688 depth 13
theorem check14 : Range 152458423671 154061841560 :=
  ticket 2113536 13 data14 152458423671 154061841560 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large011.bin" at 122880 depth 13
theorem check15 : Range 154061841560 155673646629 :=
  ticket 2113536 13 data15 154061841560 155673646629 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 130891915320 155673646629 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large011
end PrimeWindows
#print axioms PrimeWindows.Large011.covers
