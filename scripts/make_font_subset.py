"""발표에 쓰인 글자만 남긴 Noto Sans KR 서브셋 폰트 생성 (HTML에 내장용).

PC마다 기본 한글 글꼴(맑은 고딕 등)이 달라 글자 폭·줄 높이가 바뀌면 슬라이드 아래쪽이 잘린다.
폰트를 HTML에 넣어 두면 어느 PC에서 열어도 같은 배치가 나온다.

실행:  python scripts/make_font_subset.py   (발표자료 폴더에서, qmd 글자를 고친 뒤 다시 실행)
입력:  ~/.fonts/NotoSansKR-var.ttf (SIL Open Font License)
출력:  fonts/NotoSansKR-subset.woff2
"""
import os
import string

from fontTools import subset

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = os.path.expanduser("~/.fonts/NotoSansKR-var.ttf")
OUT = os.path.join(ROOT, "fonts", "NotoSansKR-subset.woff2")
os.makedirs(os.path.dirname(OUT), exist_ok=True)

chars = set(string.printable)
chars |= set("·–—−→←↔×÷≤≥≈±°µ‰…“”‘’′″•▪①②③④⑤ⅰⅱⅲ₀₁₂₃₄₅₆₇₈₉⁰¹²³αβγδεηθλμνπρσφψωΔΣΩ∂∞√")
for name in os.listdir(ROOT):
    if name.endswith(".qmd"):
        chars |= set(open(os.path.join(ROOT, name), encoding="utf-8").read())
chars = {c for c in chars if c.isprintable() or c == " "}

opts = subset.Options()
opts.flavor = "woff2"
opts.layout_features = ["*"]
opts.name_IDs = ["*"]
opts.notdef_outline = True
font = subset.load_font(SRC, opts)
sub = subset.Subsetter(opts)
sub.populate(text="".join(sorted(chars)))
sub.subset(font)
subset.save_font(font, OUT, opts)
print(f"{len(chars)} chars -> {OUT} ({os.path.getsize(OUT) / 1024:.0f} KB)")
