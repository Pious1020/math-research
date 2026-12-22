import Factorial
namespace PrimeWindows
namespace Large010
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large010.bin" at 0 depth 13
theorem check0 : Range 108257272640 109609032096 :=
  ticket 2113536 13 data0 108257272640 109609032096 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large010.bin" at 8192 depth 13
theorem check1 : Range 109609032096 110969202696 :=
  ticket 2113536 13 data1 109609032096 110969202696 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large010.bin" at 16384 depth 13
theorem check2 : Range 110969202696 112337762273 :=
  ticket 2113536 13 data2 110969202696 112337762273 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large010.bin" at 24576 depth 13
theorem check3 : Range 112337762273 113714663370 :=
  ticket 2113536 13 data3 112337762273 113714663370 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large010.bin" at 32768 depth 13
theorem check4 : Range 113714663370 115099997559 :=
  ticket 2113536 13 data4 113714663370 115099997559 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large010.bin" at 40960 depth 13
theorem check5 : Range 115099997559 116493719294 :=
  ticket 2113536 13 data5 115099997559 116493719294 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large010.bin" at 49152 depth 13
theorem check6 : Range 116493719294 117895786301 :=
  ticket 2113536 13 data6 116493719294 117895786301 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large010.bin" at 57344 depth 13
theorem check7 : Range 117895786301 119306283984 :=
  ticket 2113536 13 data7 117895786301 119306283984 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large010.bin" at 65536 depth 13
theorem check8 : Range 119306283984 120725170215 :=
  ticket 2113536 13 data8 119306283984 120725170215 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large010.bin" at 73728 depth 13
theorem check9 : Range 120725170215 122152292214 :=
  ticket 2113536 13 data9 120725170215 122152292214 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large010.bin" at 81920 depth 13
theorem check10 : Range 122152292214 123587952716 :=
  ticket 2113536 13 data10 122152292214 123587952716 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large010.bin" at 90112 depth 13
theorem check11 : Range 123587952716 125032001630 :=
  ticket 2113536 13 data11 123587952716 125032001630 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large010.bin" at 98304 depth 13
theorem check12 : Range 125032001630 126484346868 :=
  ticket 2113536 13 data12 125032001630 126484346868 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large010.bin" at 106496 depth 13
theorem check13 : Range 126484346868 127945170150 :=
  ticket 2113536 13 data13 126484346868 127945170150 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large010.bin" at 114688 depth 13
theorem check14 : Range 127945170150 129414382931 :=
  ticket 2113536 13 data14 127945170150 129414382931 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large010.bin" at 122880 depth 13
theorem check15 : Range 129414382931 130891915320 :=
  ticket 2113536 13 data15 129414382931 130891915320 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 108257272640 130891915320 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large010
end PrimeWindows
#print axioms PrimeWindows.Large010.covers
