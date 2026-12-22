import Factorial
namespace PrimeWindows
namespace Large016
set_option maxHeartbeats 0
set_option maxRecDepth 2000
def data0 : Nat := proposeBlock "payload/Large016.bin" at 0 depth 13
theorem check0 : Range 276272290620 278429187531 :=
  ticket 2113536 13 data0 276272290620 278429187531 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data1 : Nat := proposeBlock "payload/Large016.bin" at 8192 depth 13
theorem check1 : Range 278429187531 280594592991 :=
  ticket 2113536 13 data1 278429187531 280594592991 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data2 : Nat := proposeBlock "payload/Large016.bin" at 16384 depth 13
theorem check2 : Range 280594592991 282768362693 :=
  ticket 2113536 13 data2 280594592991 282768362693 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data3 : Nat := proposeBlock "payload/Large016.bin" at 24576 depth 13
theorem check3 : Range 282768362693 284950543700 :=
  ticket 2113536 13 data3 282768362693 284950543700 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data4 : Nat := proposeBlock "payload/Large016.bin" at 32768 depth 13
theorem check4 : Range 284950543700 287140910561 :=
  ticket 2113536 13 data4 284950543700 287140910561 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data5 : Nat := proposeBlock "payload/Large016.bin" at 40960 depth 13
theorem check5 : Range 287140910561 289339867685 :=
  ticket 2113536 13 data5 287140910561 289339867685 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data6 : Nat := proposeBlock "payload/Large016.bin" at 49152 depth 13
theorem check6 : Range 289339867685 291547054286 :=
  ticket 2113536 13 data6 289339867685 291547054286 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data7 : Nat := proposeBlock "payload/Large016.bin" at 57344 depth 13
theorem check7 : Range 291547054286 293762786616 :=
  ticket 2113536 13 data7 291547054286 293762786616 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data8 : Nat := proposeBlock "payload/Large016.bin" at 65536 depth 13
theorem check8 : Range 293762786616 295986722844 :=
  ticket 2113536 13 data8 293762786616 295986722844 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data9 : Nat := proposeBlock "payload/Large016.bin" at 73728 depth 13
theorem check9 : Range 295986722844 298219231806 :=
  ticket 2113536 13 data9 295986722844 298219231806 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data10 : Nat := proposeBlock "payload/Large016.bin" at 81920 depth 13
theorem check10 : Range 298219231806 300460094796 :=
  ticket 2113536 13 data10 298219231806 300460094796 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data11 : Nat := proposeBlock "payload/Large016.bin" at 90112 depth 13
theorem check11 : Range 300460094796 302709379376 :=
  ticket 2113536 13 data11 300460094796 302709379376 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data12 : Nat := proposeBlock "payload/Large016.bin" at 98304 depth 13
theorem check12 : Range 302709379376 304967043695 :=
  ticket 2113536 13 data12 302709379376 304967043695 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data13 : Nat := proposeBlock "payload/Large016.bin" at 106496 depth 13
theorem check13 : Range 304967043695 307233101426 :=
  ticket 2113536 13 data13 304967043695 307233101426 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data14 : Nat := proposeBlock "payload/Large016.bin" at 114688 depth 13
theorem check14 : Range 307233101426 309507422118 :=
  ticket 2113536 13 data14 307233101426 309507422118 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
def data15 : Nat := proposeBlock "payload/Large016.bin" at 122880 depth 13
theorem check15 : Range 309507422118 311790258443 :=
  ticket 2113536 13 data15 309507422118 311790258443 common common_dvd common_gt
    (by decide +kernel) (by decide +kernel)
theorem covers : Range 276272290620 311790258443 := (merge (merge (merge (merge check0 check1) (merge check2 check3)) (merge (merge check4 check5) (merge check6 check7))) (merge (merge (merge check8 check9) (merge check10 check11)) (merge (merge check12 check13) (merge check14 check15))))
end Large016
end PrimeWindows
#print axioms PrimeWindows.Large016.covers
