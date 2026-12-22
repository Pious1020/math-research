import Factorial
namespace PrimeWindows
namespace Large022
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large022.bin" at 0 depth 13
theorem check0 : Range 521587097819 524549360099 :=
  ticket 2113536 13 data0 521587097819 524549360099 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large022.bin" at 8192 depth 13
theorem check1 : Range 524549360099 527519862771 :=
  ticket 2113536 13 data1 524549360099 527519862771 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large022.bin" at 16384 depth 13
theorem check2 : Range 527519862771 530498580726 :=
  ticket 2113536 13 data2 527519862771 530498580726 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large022.bin" at 24576 depth 13
theorem check3 : Range 530498580726 533485729674 :=
  ticket 2113536 13 data3 530498580726 533485729674 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large022.bin" at 32768 depth 13
theorem check4 : Range 533485729674 536481542571 :=
  ticket 2113536 13 data4 533485729674 536481542571 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large022.bin" at 40960 depth 13
theorem check5 : Range 536481542571 539485733606 :=
  ticket 2113536 13 data5 536481542571 539485733606 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large022.bin" at 49152 depth 13
theorem check6 : Range 539485733606 542498058948 :=
  ticket 2113536 13 data6 539485733606 542498058948 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large022.bin" at 57344 depth 13
theorem check7 : Range 542498058948 545519037909 :=
  ticket 2113536 13 data7 542498058948 545519037909 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large022.bin" at 65536 depth 13
theorem check8 : Range 545519037909 548548090628 :=
  ticket 2113536 13 data8 545519037909 548548090628 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large022.bin" at 73728 depth 13
theorem check9 : Range 548548090628 551585692691 :=
  ticket 2113536 13 data9 548548090628 551585692691 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large022.bin" at 81920 depth 13
theorem check10 : Range 551585692691 554631834878 :=
  ticket 2113536 13 data10 551585692691 554631834878 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large022.bin" at 90112 depth 13
theorem check11 : Range 554631834878 557686207388 :=
  ticket 2113536 13 data11 554631834878 557686207388 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large022.bin" at 98304 depth 13
theorem check12 : Range 557686207388 560748792651 :=
  ticket 2113536 13 data12 557686207388 560748792651 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large022.bin" at 106496 depth 13
theorem check13 : Range 560748792651 563819783595 :=
  ticket 2113536 13 data13 560748792651 563819783595 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large022.bin" at 114688 depth 13
theorem check14 : Range 563819783595 566899476581 :=
  ticket 2113536 13 data14 563819783595 566899476581 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large022.bin" at 122880 depth 13
theorem check15 : Range 566899476581 569987456081 :=
  ticket 2113536 13 data15 566899476581 569987456081 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 521587097819 569987456081 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large022
end PrimeWindows
#print axioms PrimeWindows.Large022.covers
