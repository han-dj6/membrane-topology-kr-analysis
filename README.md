# 소수성 후보 구간 + K/R 기반 막 방향 추정

> **소수성으로 찾은 막관통 후보 구간의 방향을 추정할 수 있을까? — 주변 K/R 분포와 UniProt 위상 주석의 비교**

단백질 아미노산 서열의 구간별 평균 소수성(Kyte–Doolittle, window 19)으로 막관통(TM) 후보 위치를 탐색하고, 후보 구간 양옆(flank)의 라이신(K)·아르기닌(R) 분포를 비교하여 세포질 쪽 방향을 추정하는 **Positive-inside rule** 분석 파이프라인입니다.

---

## 1. 연구 목적 및 분석 대상 단백질 (총 9종)

**"막관통 구간 양옆의 K/R 개수를 비교하는 간단한 규칙이, 알려진 막 방향(UniProt 주석)과 얼마나 일치하는가?"**

본 저장소는 막 환경과 단백질 생합성 배경이 서로 다른 **세균·고세균·진핵생물·바이러스**의 $\alpha$-나선형 막단백질 및 음성 대조군(총 9종)을 동일한 조건으로 분석하여, 국소 K/R 규칙의 유용성과 한계(경계 오차, flank 길이 변화, 신호펩타이드, 짧은 루프 등)를 비교·평가합니다.

| 단백질 (UniProt) | 분류 (Group) | 구조 유형 | 선정 배경 및 검증 포인트 |
| :--- | :--- | :--- | :--- |
| **EGFR** (`P00533`) | 진핵 (`eukaryota`) | 단일 Type I (C-세포질) | ER을 거쳐 세포막으로 이동하는 기본 비교 기준, 신호펩타이드 제외 검증 |
| **PD-L1** (`Q9NZQ7`) | 진핵 (`eukaryota`) | 단일 Type I (C-세포질) | EGFR과 동일한 Type I 항암 표적 단백질에서의 결과 일관성 검증 |
| **TNF** (`P01375`) | 진핵 (`eukaryota`) | 단일 Type II (N-세포질) | 반대 방향(N쪽 세포질) 구분력 및 flank 길이·경계 민감도 검증 |
| **cAR1** (`P13773`) | 진핵 (`eukaryota`) | 다중 7-TM | 진핵 GPCR 계열 다중 막관통 단백질의 국소 판정과 전체 위상 일치 여부 |
| **Lysozyme** (`P61626`) | 진핵 (`eukaryota`) | 비막관통 (0-TM 대조군) | 막관통이 없는 분비 단백질에서 신호펩타이드 필터링 및 오탐 차단 검증 |
| **FtsI** (`P0AD68`) | 세균 (`bacteria`) | 단일 Type II (N-세포질) | Positive-inside rule이 확립된 세균 세포질막 단일 막관통 기준 사례 |
| **LacY** (`P02920`) | 세균 (`bacteria`) | 다중 12-TM | 위상이 잘 알려진 12회 통과 세균 내막 단백질의 다중 구간 일치율 및 분할 한계 |
| **Bacteriorhodopsin** (`P02945`) | 고세균 (`archaea`) | 다중 7-TM | 막 지질 구성(에테르 결합·이소프레노이드 사슬)이 다른 고세균에서의 규칙 적용 여부 |
| **Env** (`P04578`) | 바이러스 (`virus`) | 단일 Type I (C-세포질) | 숙주 ER 막 삽입 장치를 이용하는 바이러스 외피 단백질의 숙주 세포질 기준 방향성 |

> **해석 시 주의:** 본 분석은 서로 다른 생물학적 배경에서 고른 대표 사례를 비교하는 데 목적이 있으며, 집단 전체의 정확도나 우열을 일반화하지 않습니다.

---

## 2. 저장소 구성

원본 `hydropathy_window.py`의 출력 CSV를 그대로 받아 추가 분석하며, 원본 파일을 수정하거나 import하지 않습니다. 각 단백질별로 FASTA, 소수성 CSV, 주석 CSV를 두고 개별 결과 폴더를 생성하는 구조입니다.

```text
.
├── README.md                    # 프로젝트 개요, 실행 방법 및 9종 분석 요약
├── requirements.txt             # 필요한 Python 라이브러리 (biopython, matplotlib 등)
├── hydropathy_window.py         # (원본) window 기반 KD 평균 소수성 계산 스크립트
├── topology_analysis.py         # K/R 기반 막 방향 추정, 주석 비교 및 그래프 생성
├── test_topology_analysis.py    # 단위·통합 테스트
├── annotations_template.csv     # 주석 CSV 작성용 빈 양식
├── <Protein>.fasta              # 9종 단백질 입력 서열 파일
├── <Protein>_hydropathy.csv     # 9종 단백질 window 19 소수성 계산 CSV
├── <Protein>_annotations.csv    # 9종 단백질 UniProt TM/SIGNAL 주석 CSV
└── <Protein>_results/           # 9종 단백질별 상세 CSV, 요약 CSV, run_config.json 및 그래프(.png)
```

*(가상환경 폴더 `venv/` 및 `__pycache__/`는 업로드에서 제외합니다.)*

---

## 3. 설치 및 실행 (`venv` 가상환경 기준)

VS Code에서 작업 폴더를 열고 터미널에서 실행합니다. `python` 명령이 없는 환경에서는 `python3`를 사용하세요.

### 1) 가상환경(`venv`) 생성 및 라이브러리 설치

```bash
# 가상환경 생성
python -m venv venv

# 가상환경 활성화 (Windows PowerShell)
.\venv\Scripts\Activate.ps1
# 가상환경 활성화 (Windows CMD)
# venv\Scripts\activate.bat
# 가상환경 활성화 (macOS / Linux)
# source venv/bin/activate

# 필요한 라이브러리 설치 (Biopython, Matplotlib, koreanize-matplotlib)
python -m pip install -r requirements.txt
```

### 2) 소수성 계산 및 막 방향 추정 실행 (예: `Env`)

```bash
# 1. 소수성 CSV 생성 (window 19 통일)
python hydropathy_window.py Env.fasta --window 19 --out Env_hydropathy.csv

# 2. K/R 방향 추정 및 UniProt 주석 비교 실행 (flank 길이 10, 15, 20)
python topology_analysis.py Env.fasta Env_hydropathy.csv \
    --annotations Env_annotations.csv --flanks 10 15 20 --outdir Env_results
```

나머지 8종 단백질(`EGFR`, `PD-L1`, `TNF`, `cAR1`, `Lysozyme`, `FtsI`, `LacY`, `Bacteriorhodopsin`)도 위 명령어에서 파일명만 바꾸어 동일한 조건으로 실행합니다.

### 3) 추가 실행 옵션 및 동작 검증

```bash
# 주석 없이 탐색적으로 실행 (신호펩타이드 제외 및 UniProt 방향 비교 미수행)
python topology_analysis.py Env.fasta Env_hydropathy.csv --outdir Env_exploratory

# 내장 단위·통합 테스트 및 인공 서열 데모 실행
python topology_analysis.py --test
python -m unittest -v test_topology_analysis.py
python topology_analysis.py --demo --outdir my_demo
```

---

## 4. `annotations.csv` 작성법 및 규칙

`annotations_template.csv`를 복사해 `<Protein>_annotations.csv`로 저장합니다. 각 `TM`/`SIGNAL` 구간에 한 줄을 사용하며, 모든 좌표는 FASTA 원본 기준 **1부터 시작(1-based)하고 양 끝을 포함**합니다.

| 열 | 내용 |
| :--- | :--- |
| `protein_id` | 기존 CSV의 `protein_id` 및 FASTA 첫 ID와 정확히 일치해야 함 |
| `group` | `bacteria` / `archaea` / `eukaryota` / `virus` |
| `feature` | `TM`(막관통 $\alpha$-나선) 또는 `SIGNAL`(절단되는 신호펩타이드) |
| `start`, `end` | 해당 구간의 시작·끝 잔기 번호 |
| `cytoplasmic_side` | 해당 TM의 N쪽이 세포질이면 `N`, C쪽이면 `C`, 모르면 `UNKNOWN` |
| `source` | UniProt 접근번호, 아이소폼/서열 버전, 확인 날짜 또는 URL |
| `evidence` | 실험적 근거인지 계산 예측인지 등 주석 근거 메모 |

### 주요 분석 규칙

1. **소수성 후보 추출:** 반올림된 입력 CSV 점수가 `> 1.6`인 중심 위치를 연속 구간으로 묶습니다. 후보의 `support` 범위가 주석 `SIGNAL`과 조금이라도 겹치면 `SIGNAL_SUPPORT_OVERLAP`으로 자동 제외합니다.
2. **두 경계 조건 분리 평가:**
   * `annotated`: UniProt 주석 TM 경계를 사용한 기준 평가
   * `candidate_centers`: 소수성 기준으로 찾은 중심 구간 경계를 사용한 탐색적 평가 (1:1 대응 `ONE_TO_ONE`만 비교하며 분할·중복 대응은 `AMBIGUOUS_OVERLAP` 처리)
3. **Flank 추출 및 방향 판정:**
   * 양옆에서 지정 길이(10, 15, 20개)를 자르되 TM 자체는 제외하고, 인접 TM/`SIGNAL`이나 서열 끝을 만나면 절단합니다.
   * $\Delta\text{KR} = \text{C쪽(K+R)} - \text{N쪽(K+R)}$ 계산 후 양수면 `C`, 음수면 `N`을 세포질로 추정하며, 동률은 `UNDECIDED`, 한쪽 이상 flank가 비면 `INSUFFICIENT`로 보류합니다.

---

## 5. 출력 파일 구성 (`<Protein>_results/`)

1. `protein_index.csv`: 단백질 ID, 서열 길이, 분류군, 창 크기, 후보 수, 주석 TM 수 요약
2. `protein_001_hydropathy.png`: 위치별 KD 소수성 선그래프 및 후보 중심 구간·주석 TM·신호펩타이드 트랙
3. `topology_results.csv`: 구간별·경계 조건별·flank 길이별 상세 결과(실제 flank 서열 및 좌표 포함)
4. `protein_001_annotated_KR_1.png`, `protein_001_candidate_centers_KR_1.png`: 조건별 N/C flank K/R 막대그래프
5. `comparison_summary.csv`: `MATCH` / `MISMATCH` / `UNDECIDED` / `INSUFFICIENT` / `NOT_COMPARABLE` / `EXCLUDED` 집계표
6. `run_config.json`: 분석 파라미터, 입력 파일 SHA-256 해시, 경계·신호 처리 규칙

---

## 6. 9종 단백질 분석 결과 요약 (Flank 20 기준)

| 단백질 | 유형 | 주석 경계 (`annotated`) | 소수성 후보 경계 (`candidate_centers`) | 비고 |
| :--- | :--- | :--- | :--- | :--- |
| **EGFR** | 1-TM (Type I) | **1/1 MATCH** | 1 MATCH, 1 EXCLUDED | 신호펩타이드 1건 정상 제외 |
| **PD-L1** | 1-TM (Type I) | **1/1 MATCH** | 1 MATCH, 1 EXCLUDED | EGFR과 동일한 Type I 일관성 확인 |
| **FtsI** | 1-TM (Type II) | **1/1 MATCH** | **1/1 MATCH** | 세균 단일 막관통 전 조건 일치 |
| **Env** | 1-TM (Type I) | **1/1 MATCH** | 1 MATCH, 2 NOT_COMPARABLE | 후보 분할 및 520번대 비막관통 피크 발생 |
| **TNF** | 1-TM (Type II) | **1/1 MATCH** (Flank 10·15 보류) | **1/1 MATCH** | 반대 방향(N-세포질) 구분 및 조건 민감도 확인 |
| **LacY** | 12-TM | **12/12 MATCH** (Flank 10: 11/12) | 6 MATCH, 1 UNDECIDED, 7 NOT_COMPARABLE | 주석 경계 100% 일치 vs 후보 구간 분할 |
| **cAR1** | 7-TM | **7/7 MATCH** (Flank 10: 5/7) | 1 MATCH, 1 UNDECIDED, 4 NOT_COMPARABLE | Flank 확장 시 보류 해소 |
| **Bacteriorhodopsin** | 7-TM | **5/7 MATCH**, 1 MISMATCH, 1 UNDECIDED | 2 MATCH, 1 MISMATCH, 1 UNDECIDED, 2 NOT_COMPARABLE | 짧은 루프(7잔기) 편향으로 `A4` 불일치 |
| **Lysozyme** | 0-TM (대조군) | TM 0개 | 1 EXCLUDED (오탐 0건) | 신호펩타이드 제외 규칙 정상 작동 |

### 핵심 결론

* **단일 막관통 및 음성 대조군 검증:** 분류군(진핵·세균·바이러스)과 방향(Type I·II)에 관계없이 단일 막관통 5종 모두 주석 경계 기준 100% 일치했으며, 비막관통 대조군(리소자임)에서도 오탐을 완전히 차단했습니다.
* **다중 막관통 및 경계 민감도 한계:** 7-TM·12-TM 단백질에서는 소수성이 낮은 일부 구간 누락, 후보 구간 분할(`NOT_COMPARABLE`), 짧은 루프의 국소 편향(`Bacteriorhodopsin` A4 불일치)이 나타났습니다.
* **종합 해석:** **소수성은 막관통 후보 위치의 단서를, 주변 K/R 분포는 방향의 단서를 제공한다.** 다만 두 정보만으로 실제 위치와 방향을 확정할 수는 없으며, 경계 설정·flank 길이·주석 검증을 함께 평가해야 합니다.