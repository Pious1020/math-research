import Factorial
namespace PrimeWindows
namespace Large009
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large009.bin" at 0 depth 13
theorem check0 : Range 87769888649 88987468284 :=
  ticket 2113536 13 data0 87769888649 88987468284 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large009.bin" at 8192 depth 13
theorem check1 : Range 88987468284 90213435239 :=
  ticket 2113536 13 data1 88987468284 90213435239 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large009.bin" at 16384 depth 13
theorem check2 : Range 90213435239 91447659966 :=
  ticket 2113536 13 data2 90213435239 91447659966 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large009.bin" at 24576 depth 13
theorem check3 : Range 91447659966 92690401365 :=
  ticket 2113536 13 data3 91447659966 92690401365 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large009.bin" at 32768 depth 13
theorem check4 : Range 92690401365 93941529539 :=
  ticket 2113536 13 data4 92690401365 93941529539 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large009.bin" at 40960 depth 13
theorem check5 : Range 93941529539 95201047626 :=
  ticket 2113536 13 data5 93941529539 95201047626 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large009.bin" at 49152 depth 13
theorem check6 : Range 95201047626 96468847245 :=
  ticket 2113536 13 data6 95201047626 96468847245 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large009.bin" at 57344 depth 13
theorem check7 : Range 96468847245 97745139185 :=
  ticket 2113536 13 data7 96468847245 97745139185 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large009.bin" at 65536 depth 13
theorem check8 : Range 97745139185 99029818040 :=
  ticket 2113536 13 data8 97745139185 99029818040 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large009.bin" at 73728 depth 13
theorem check9 : Range 99029818040 100322839608 :=
  ticket 2113536 13 data9 99029818040 100322839608 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large009.bin" at 81920 depth 13
theorem check10 : Range 100322839608 101624296320 :=
  ticket 2113536 13 data10 100322839608 101624296320 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large009.bin" at 90112 depth 13
theorem check11 : Range 101624296320 102934140540 :=
  ticket 2113536 13 data11 101624296320 102934140540 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large009.bin" at 98304 depth 13
theorem check12 : Range 102934140540 104252253951 :=
  ticket 2113536 13 data12 102934140540 104252253951 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large009.bin" at 106496 depth 13
theorem check13 : Range 104252253951 105578872776 :=
  ticket 2113536 13 data13 104252253951 105578872776 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large009.bin" at 114688 depth 13
theorem check14 : Range 105578872776 106913877789 :=
  ticket 2113536 13 data14 105578872776 106913877789 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large009.bin" at 122880 depth 13
theorem check15 : Range 106913877789 108257272640 :=
  ticket 2113536 13 data15 106913877789 108257272640 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 87769888649 108257272640 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large009
end PrimeWindows
#print axioms PrimeWindows.Large009.covers
