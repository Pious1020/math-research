import Factorial
namespace PrimeWindows
namespace Large044
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large044.bin" at 0 depth 13
theorem check0 : Range 2082367464935 2088281552891 :=
  ticket 2113536 13 data0 2082367464935 2088281552891 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large044.bin" at 8192 depth 13
theorem check1 : Range 2088281552891 2094204574914 :=
  ticket 2113536 13 data1 2088281552891 2094204574914 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large044.bin" at 16384 depth 13
theorem check2 : Range 2094204574914 2100135371084 :=
  ticket 2113536 13 data2 2094204574914 2100135371084 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large044.bin" at 24576 depth 13
theorem check3 : Range 2100135371084 2106074725833 :=
  ticket 2113536 13 data3 2100135371084 2106074725833 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large044.bin" at 32768 depth 13
theorem check4 : Range 2106074725833 2112022258221 :=
  ticket 2113536 13 data4 2106074725833 2112022258221 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large044.bin" at 40960 depth 13
theorem check5 : Range 2112022258221 2117978794136 :=
  ticket 2113536 13 data5 2112022258221 2117978794136 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large044.bin" at 49152 depth 13
theorem check6 : Range 2117978794136 2123943641366 :=
  ticket 2113536 13 data6 2117978794136 2123943641366 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large044.bin" at 57344 depth 13
theorem check7 : Range 2123943641366 2129916430520 :=
  ticket 2113536 13 data7 2123943641366 2129916430520 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large044.bin" at 65536 depth 13
theorem check8 : Range 2129916430520 2135897896103 :=
  ticket 2113536 13 data8 2129916430520 2135897896103 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large044.bin" at 73728 depth 13
theorem check9 : Range 2135897896103 2141887722878 :=
  ticket 2113536 13 data9 2135897896103 2141887722878 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large044.bin" at 81920 depth 13
theorem check10 : Range 2141887722878 2147885470740 :=
  ticket 2113536 13 data10 2141887722878 2147885470740 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large044.bin" at 90112 depth 13
theorem check11 : Range 2147885470740 2153892077765 :=
  ticket 2113536 13 data11 2147885470740 2153892077765 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large044.bin" at 98304 depth 13
theorem check12 : Range 2153892077765 2159906730210 :=
  ticket 2113536 13 data12 2153892077765 2159906730210 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large044.bin" at 106496 depth 13
theorem check13 : Range 2159906730210 2165930236275 :=
  ticket 2113536 13 data13 2159906730210 2165930236275 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large044.bin" at 114688 depth 13
theorem check14 : Range 2165930236275 2171962197873 :=
  ticket 2113536 13 data14 2165930236275 2171962197873 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large044.bin" at 122880 depth 13
theorem check15 : Range 2171962197873 2178002556456 :=
  ticket 2113536 13 data15 2171962197873 2178002556456 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 2082367464935 2178002556456 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large044
end PrimeWindows
#print axioms PrimeWindows.Large044.covers
