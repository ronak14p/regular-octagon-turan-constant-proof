# Certificate verification

Python 3.14.8, standard library only. Both commands ran from the repository root and exited with status 0. The 41 named bounds agree after upward rounding to trillionths. All 33 deliberately invalid inputs were rejected (16 primary, 17 independent). The largest computed tent bound is 0.828292809905 at N = 11. Both programs handle N = 2 separately.

The checks cover the supplied integers and finite estimates. They do not formalize the analytic proof or reproduce the node search.

## verify_primary.py

```text
python3 -B verify_primary.py
lower 2*(sqrt(2)-1), auxiliary tent 361/2304
rejected corner
rejected sectors
rejected radius_denominator
rejected grid
rejected ('gram', 0, 0)
rejected ('gram', 0, 1)
rejected ('gram', 1, 3)
tent3 3 upper ceil(1e12*bound) 619047619048
tent4 3 upper ceil(1e12*bound) 500000000001
tent5 10 upper ceil(1e12*bound) 783022774255
tent6 14 upper ceil(1e12*bound) 744494852913
tent7 18 upper ceil(1e12*bound) 722097835955
tent8 24 upper ceil(1e12*bound) 810973530295
tent9 32 upper ceil(1e12*bound) 783141138764
tent10 42 upper ceil(1e12*bound) 779055916869
tent11 49 upper ceil(1e12*bound) 828292809905
tent12 57 upper ceil(1e12*bound) 805412810053
rejected ('node', 0)
rejected ('node', 1)
rejected ('node', 2)
rejected ('node', 3)
rejected ('node', 4)
rejected lost node
rejected false support
tent13 70 upper ceil(1e12*bound) 785023632983
tent14 79 upper ceil(1e12*bound) 769176891372
tent15 94 upper ceil(1e12*bound) 807713208365
tent16 105 upper ceil(1e12*bound) 787633543876
tent17 122 upper ceil(1e12*bound) 814540114139
tent18 134 upper ceil(1e12*bound) 805975445455
tent19 147 upper ceil(1e12*bound) 789808125352
tent20 167 upper ceil(1e12*bound) 810574976390
tent21 181 upper ceil(1e12*bound) 805215523117
tent22 203 upper ceil(1e12*bound) 819989343302
tent23 219 upper ceil(1e12*bound) 808264704876
tent24 235 upper ceil(1e12*bound) 804908366894
tent25 260 upper ceil(1e12*bound) 816105990170
tent26 278 upper ceil(1e12*bound) 821680106454
tent27 305 upper ceil(1e12*bound) 824394495933
tent28 324 upper ceil(1e12*bound) 814275190479
tent29 353 upper ceil(1e12*bound) 819130816557
tent30 374 upper ceil(1e12*bound) 823469673058
tent31 395 upper ceil(1e12*bound) 813195017417
tent32 427 upper ceil(1e12*bound) 827379323419
tent33 450 upper ceil(1e12*bound) 819599624422
tent34 484 upper ceil(1e12*bound) 821425987492
tent35 508 upper ceil(1e12*bound) 825057853885
tent36 533 upper ceil(1e12*bound) 816392629603
tent37 570 upper ceil(1e12*bound) 818685948086
tent38 596 upper ceil(1e12*bound) 822542153739
tent39 635 upper ceil(1e12*bound) 822572987622
tent40 663 upper ceil(1e12*bound) 827067948171
tent41 691 upper ceil(1e12*bound) 820923194666
n24 250 upper ceil(1e12*bound) 836751388082
n41 716 upper ceil(1e12*bound) 834603207540
rejected n41 overweight
rejected n41 missing atom
compact dual support, global bound, tail and ratio verified
```

## verify_independent.py

```text
python3 -B verify_independent.py
half area (-16+16 sqrt(2))/8; tent 361/2304
failed as intended corner
failed as intended sectors
failed as intended grid
failed as intended radius_denominator
failed as intended zero pivot 0
failed as intended zero pivot 1
failed as intended zero pivot 2
failed as intended zero pivot 3
n24 upper in trillionths 836751388082
n41 upper in trillionths 834603207540
failed as intended n41 removed maximum
failed as intended n41 mass surplus
support, compact global estimate, tail and ratio pass
tent41 upper in trillionths 820923194666
tent40 upper in trillionths 827067948171
tent39 upper in trillionths 822572987622
tent38 upper in trillionths 822542153739
tent37 upper in trillionths 818685948086
tent36 upper in trillionths 816392629603
tent35 upper in trillionths 825057853885
tent34 upper in trillionths 821425987492
tent33 upper in trillionths 819599624422
tent32 upper in trillionths 827379323419
tent31 upper in trillionths 813195017417
tent30 upper in trillionths 823469673058
tent29 upper in trillionths 819130816557
tent28 upper in trillionths 814275190479
tent27 upper in trillionths 824394495933
tent26 upper in trillionths 821680106454
tent25 upper in trillionths 816105990170
tent24 upper in trillionths 804908366894
tent23 upper in trillionths 808264704876
tent22 upper in trillionths 819989343302
tent21 upper in trillionths 805215523117
tent20 upper in trillionths 810574976390
tent19 upper in trillionths 789808125352
tent18 upper in trillionths 805975445455
tent17 upper in trillionths 814540114139
tent16 upper in trillionths 787633543876
tent15 upper in trillionths 807713208365
tent14 upper in trillionths 769176891372
tent13 upper in trillionths 785023632983
tent12 upper in trillionths 805412810053
failed as intended extra atom 0
failed as intended extra atom 1
failed as intended extra atom 2
failed as intended extra atom 3
failed as intended empty
failed as intended reflected half
failed as intended wrong grid
tent11 upper in trillionths 828292809905
tent10 upper in trillionths 779055916869
tent9 upper in trillionths 783141138764
tent8 upper in trillionths 810973530295
tent7 upper in trillionths 722097835955
tent6 upper in trillionths 744494852913
tent5 upper in trillionths 783022774255
tent4 upper in trillionths 500000000001
tent3 upper in trillionths 619047619048
```

