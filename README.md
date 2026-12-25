# Structural Model Checks

Twelve small structures with exact answers. Build them in SAP2000, ETABS, OpenSees, Abaqus or your own code before you trust the model of a real building. If a number is off, the notes below say where to look first.

[راهنمای فارسی](#راهنمای-فارسی)

## Data for every check

IPE 300 in steel, bending about its strong axis. Units are kN, m, t and s.

| E | A | I | Mass | Span L | Column height H | Uniform load w | Point load P |
|---|---|---|---|---|---|---|---|
| 200 GPa | 53.8 cm² | 8356 cm⁴ | 42.2 kg/m | 6 m | 4 m | 10 kN/m | 20 kN |

## The checks

| # | Structure | Result | Exact value |
|---|---|---|---|
| 1 | Simple beam, w on the whole span | midspan deflection, moment | 10.10 mm, 45 kN m |
| 2 | Cantilever of length L, P at the tip | tip deflection, fixed-end moment | 86.17 mm, 120 kN m |
| 3 | Beam fixed at both ends, w | midspan deflection, end moment | 2.020 mm, 30 kN m |
| 4 | Fixed at one end, roller at the other, w | roller reaction, fixed-end moment | 22.5 kN, 45 kN m |
| 5 | Two equal spans of length L, w | middle reaction, moment over it | 75 kN, 45 kN m |
| 6 | Beam fixed at both ends, one end settles 10 mm | end moment | 27.85 kN m |
| 7 | Bar fixed at both ends, heated by 30 K, α = 1.2e-5 | axial compression | 387.4 kN |
| 8 | Fixed-base portal, span L, height H, P sideways at beam level | base moment, sway | 24 kN m, 5.106 mm |
| 9 | Two pinned bars from (±3, 4) m to (0, 0), P downwards at (0, 0) | bar tension, joint deflection | 12.5 kN, 0.0726 mm |
| 10 | Column of height H: pinned-pinned, fixed-free, fixed-pinned, fixed-fixed | elastic critical load | 10309, 2577, 21089, 41235 kN |
| 11 | Simple beam, own mass only | first two bending frequencies | 27.46, 109.8 Hz |
| 12 | Cantilever column of height H, own mass only | first frequency | 22.01 Hz |

The formulas are in [`checks.py`](checks.py), and all 23 values are in [`checks.csv`](checks.csv).

## If your model disagrees

- **Deflection of check 1 is about 2 % high.** Your software adds shear deformation, which gives 0.23 mm here (shear area 25.7 cm²). That is correct physics, but not part of the exact value. Turn it off for this comparison.
- **Checks 1, 3, 4 and 5 are all about 4 % high.** The self-weight (0.41 kN/m) is included in the load case.
- **Check 8 gives 24.13 and 23.91 kN m at the two bases.** The formula ignores axial strain in the members. Both numbers are right for their own assumption.
- **Check 10 is far too low.** A 3D model finds weak-axis buckling first. Restrain the out-of-plane direction. These loads are elastic and far above the yield load of the section.
- **Checks 10 and 11 are a few percent high.** Divide the member. One element per member is not enough here:

| Elements per member | Critical load error, pinned-pinned | First frequency error, simple beam |
|---|---|---|
| 1 | 21.6 % | 11.0 % |
| 2 | 0.75 % | 0.40 % |
| 4 | 0.05 % | 0.03 % |

- **A frequency is off by a factor of about 3.** The mass was entered as a weight. Divide by g.

## Run it

`frame2d.py` is a 2D frame solver in about 150 lines (statics, linear buckling, frequencies) that you can read in one sitting. It reproduces every value within 0.06 %.

```bash
pip install numpy
python checks.py
python -m unittest
```

The same solver and checks are in the `matlab` folder. `structuralChecks` prints the table:

```matlab
cd matlab
structuralChecks
runTests
```

<div dir="rtl">

## راهنمای فارسی

پیش از مدل کردن ساختمان پایان‌نامه، این دوازده سازه کوچک را در نرم‌افزار خودتان بسازید. جواب دقیق همه آن‌ها در جدول بالا هست. اگر عدد شما یکی شد، یعنی واحدها، تکیه‌گاه‌ها و تعریف مقطع را درست وارد کرده‌اید.

۱. مقطع IPE 300 و فولاد را با عددهای جدول اول تعریف کنید.

۲. از سازه‌های ۱ تا ۵ شروع کنید. این‌ها بارگذاری و تکیه‌گاه را می‌سنجند.

۳. سازه‌های ۶ و ۷ نشست تکیه‌گاه و بار حرارتی را می‌سنجند.

۴. برای کمانش و ارتعاش (۱۰ تا ۱۲) هر عضو را دست‌کم به چهار جزء تقسیم کنید.

۵. جدول مقایسه را در پیوست گزارش بگذارید: جواب دقیق، جواب نرم‌افزار و درصد اختلاف.

اختلاف‌های رایج و علت آن‌ها در بخش «If your model disagrees» آمده است: تغییرشکل برشی، وزن خود عضو، کمانش حول محور ضعیف و جرمی که به جای آن وزن وارد شده است.

این مجموعه را تیم شریف پروژه ساخته است. راهنمای ما برای [گرایش‌های مهندسی عمران و موضوع پروژه](https://sharifpr.ir/مهندسی-عمران/) هم رایگان است. استفاده و تغییر آزاد است (مجوز MIT).

</div>
