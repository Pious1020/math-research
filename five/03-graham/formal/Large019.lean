import Factorial
namespace PrimeWindows
namespace Large019
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large019.bin" at 0 depth 13
theorem check0 : Range 389267597436 391827012369 :=
  ticket 2113536 13 data0 389267597436 391827012369 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large019.bin" at 8192 depth 13
theorem check1 : Range 391827012369 394395039521 :=
  ticket 2113536 13 data1 391827012369 394395039521 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large019.bin" at 16384 depth 13
theorem check2 : Range 394395039521 396971186775 :=
  ticket 2113536 13 data2 394395039521 396971186775 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large019.bin" at 24576 depth 13
theorem check3 : Range 396971186775 399555763754 :=
  ticket 2113536 13 data3 396971186775 399555763754 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large019.bin" at 32768 depth 13
theorem check4 : Range 399555763754 402148953800 :=
  ticket 2113536 13 data4 399555763754 402148953800 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large019.bin" at 40960 depth 13
theorem check5 : Range 402148953800 404750423156 :=
  ticket 2113536 13 data5 402148953800 404750423156 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large019.bin" at 49152 depth 13
theorem check6 : Range 404750423156 407360390571 :=
  ticket 2113536 13 data6 404750423156 407360390571 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large019.bin" at 57344 depth 13
theorem check7 : Range 407360390571 409978497600 :=
  ticket 2113536 13 data7 407360390571 409978497600 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large019.bin" at 65536 depth 13
theorem check8 : Range 409978497600 412605228828 :=
  ticket 2113536 13 data8 409978497600 412605228828 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large019.bin" at 73728 depth 13
theorem check9 : Range 412605228828 415240358394 :=
  ticket 2113536 13 data9 412605228828 415240358394 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large019.bin" at 81920 depth 13
theorem check10 : Range 415240358394 417883827951 :=
  ticket 2113536 13 data10 415240358394 417883827951 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large019.bin" at 90112 depth 13
theorem check11 : Range 417883827951 420535735538 :=
  ticket 2113536 13 data11 417883827951 420535735538 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large019.bin" at 98304 depth 13
theorem check12 : Range 420535735538 423195974739 :=
  ticket 2113536 13 data12 420535735538 423195974739 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large019.bin" at 106496 depth 13
theorem check13 : Range 423195974739 425864624778 :=
  ticket 2113536 13 data13 423195974739 425864624778 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large019.bin" at 114688 depth 13
theorem check14 : Range 425864624778 428541696968 :=
  ticket 2113536 13 data14 425864624778 428541696968 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large019.bin" at 122880 depth 13
theorem check15 : Range 428541696968 431226834401 :=
  ticket 2113536 13 data15 428541696968 431226834401 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 389267597436 431226834401 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large019
end PrimeWindows
#print axioms PrimeWindows.Large019.covers
