import Factorial
namespace PrimeWindows
namespace Large030
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large030.bin" at 0 depth 13
theorem check0 : Range 968911176119 972946777385 :=
  ticket 2113536 13 data0 968911176119 972946777385 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large030.bin" at 8192 depth 13
theorem check1 : Range 972946777385 976990941194 :=
  ticket 2113536 13 data1 972946777385 976990941194 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large030.bin" at 16384 depth 13
theorem check2 : Range 976990941194 981043240596 :=
  ticket 2113536 13 data2 976990941194 981043240596 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large030.bin" at 24576 depth 13
theorem check3 : Range 981043240596 985104231876 :=
  ticket 2113536 13 data3 981043240596 985104231876 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large030.bin" at 32768 depth 13
theorem check4 : Range 985104231876 989173485581 :=
  ticket 2113536 13 data4 985104231876 989173485581 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large030.bin" at 40960 depth 13
theorem check5 : Range 989173485581 993251062850 :=
  ticket 2113536 13 data5 989173485581 993251062850 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large030.bin" at 49152 depth 13
theorem check6 : Range 993251062850 997337026320 :=
  ticket 2113536 13 data6 993251062850 997337026320 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large030.bin" at 57344 depth 13
theorem check7 : Range 997337026320 1001431657346 :=
  ticket 2113536 13 data7 997337026320 1001431657346 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large030.bin" at 65536 depth 13
theorem check8 : Range 1001431657346 1005534456414 :=
  ticket 2113536 13 data8 1001431657346 1005534456414 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large030.bin" at 73728 depth 13
theorem check9 : Range 1005534456414 1009645766268 :=
  ticket 2113536 13 data9 1005534456414 1009645766268 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large030.bin" at 81920 depth 13
theorem check10 : Range 1009645766268 1013765143848 :=
  ticket 2113536 13 data10 1009645766268 1013765143848 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large030.bin" at 90112 depth 13
theorem check11 : Range 1013765143848 1017893153103 :=
  ticket 2113536 13 data11 1013765143848 1017893153103 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large030.bin" at 98304 depth 13
theorem check12 : Range 1017893153103 1022029346870 :=
  ticket 2113536 13 data12 1017893153103 1022029346870 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large030.bin" at 106496 depth 13
theorem check13 : Range 1022029346870 1026174295461 :=
  ticket 2113536 13 data13 1022029346870 1026174295461 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large030.bin" at 114688 depth 13
theorem check14 : Range 1026174295461 1030327548054 :=
  ticket 2113536 13 data14 1026174295461 1030327548054 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large030.bin" at 122880 depth 13
theorem check15 : Range 1030327548054 1034489164388 :=
  ticket 2113536 13 data15 1030327548054 1034489164388 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 968911176119 1034489164388 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large030
end PrimeWindows
#print axioms PrimeWindows.Large030.covers
