# 메탄올–물 증류탑 발표자료 (Quarto revealjs)

- `메탄올-물_증류탑_발표.qmd` — 원본 (Quarto Markdown, 본문 16장 + 부록 4장, 15분 발표 기준). 2026-11-27 `수정의견.md` 반영 개편
- `메탄올-물_증류탑_발표.html` — 렌더 결과 (단일 파일. 수식 표시에만 인터넷 필요). 브라우저에서 `F` 전체화면, `S` 발표자 노트, `E` 인쇄용 보기
- `custom.scss` — 테마
- `fonts/` — 발표에 쓰인 글자만 남긴 Noto Sans KR 서브셋(`scripts/make_font_subset.py`로 생성)과 `font-face.html`. HTML에 내장되어 PC 기본 글꼴과 관계없이 같은 배치로 보임 (글씨 잘림 방지)
- 2026-11-17 판(25장)은 이 저장소의 커밋 `07f1a49`에 있음
- `figures/` — 팀 GitHub 그림 + `scripts/make_figures.py`로 만든 그림
- `data/` — DWSIM UNIFAC 평형점 224개(`unifac_vle_101p3kPa.csv`), xlsx 덤프(`xlsx_dump.json`, 2026-11-17부터 `물-메탄올 증류_data_수정.xlsx` 기준), 검증 결과(`verification.json`)
- `수정권고사항.txt` — 계산 검토 의견과 반영 현황

## 다시 만들기

```bash
cd 발표자료
python scripts/make_figures.py          # 그림 + Ex 21.2 / DWSIM 작도 재현 검증
python scripts/make_font_subset.py      # qmd 글자를 고쳤으면 다시 실행 (새 글자가 폰트에 없으면 대체 글꼴로 표시됨)
quarto render 메탄올-물_증류탑_발표.qmd
```

PDF가 필요하면 HTML을 Chrome에서 `?print-pdf`를 붙여 열고 인쇄 → PDF로 저장.


수식(KaTeX)은 렌더 결과에서 CDN으로 불러오므로 발표 PC에 인터넷이 필요하다.
