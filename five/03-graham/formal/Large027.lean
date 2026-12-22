import Factorial
namespace PrimeWindows
namespace Large027
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large027.bin" at 0 depth 13
theorem check0 : Range 785061167043 788694460785 :=
  ticket 2113536 13 data0 785061167043 788694460785 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large027.bin" at 8192 depth 13
theorem check1 : Range 788694460785 792335997411 :=
  ticket 2113536 13 data1 788694460785 792335997411 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large027.bin" at 16384 depth 13
theorem check2 : Range 792335997411 795985996913 :=
  ticket 2113536 13 data2 792335997411 795985996913 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large027.bin" at 24576 depth 13
theorem check3 : Range 795985996913 799644117713 :=
  ticket 2113536 13 data3 795985996913 799644117713 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large027.bin" at 32768 depth 13
theorem check4 : Range 799644117713 803310901395 :=
  ticket 2113536 13 data4 799644117713 803310901395 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large027.bin" at 40960 depth 13
theorem check5 : Range 803310901395 806985996893 :=
  ticket 2113536 13 data5 803310901395 806985996893 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large027.bin" at 49152 depth 13
theorem check6 : Range 806985996893 810669620265 :=
  ticket 2113536 13 data6 806985996893 810669620265 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large027.bin" at 57344 depth 13
theorem check7 : Range 810669620265 814361509260 :=
  ticket 2113536 13 data7 810669620265 814361509260 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large027.bin" at 65536 depth 13
theorem check8 : Range 814361509260 818061898268 :=
  ticket 2113536 13 data8 814361509260 818061898268 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large027.bin" at 73728 depth 13
theorem check9 : Range 818061898268 821770427106 :=
  ticket 2113536 13 data9 818061898268 821770427106 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large027.bin" at 81920 depth 13
theorem check10 : Range 821770427106 825487188959 :=
  ticket 2113536 13 data10 821770427106 825487188959 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large027.bin" at 90112 depth 13
theorem check11 : Range 825487188959 829212725550 :=
  ticket 2113536 13 data11 825487188959 829212725550 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large027.bin" at 98304 depth 13
theorem check12 : Range 829212725550 832946673918 :=
  ticket 2113536 13 data12 829212725550 832946673918 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large027.bin" at 106496 depth 13
theorem check13 : Range 832946673918 836689014923 :=
  ticket 2113536 13 data13 832946673918 836689014923 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large027.bin" at 114688 depth 13
theorem check14 : Range 836689014923 840439395228 :=
  ticket 2113536 13 data14 836689014923 840439395228 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large027.bin" at 122880 depth 13
theorem check15 : Range 840439395228 844198363028 :=
  ticket 2113536 13 data15 840439395228 844198363028 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 785061167043 844198363028 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large027
end PrimeWindows
#print axioms PrimeWindows.Large027.covers
