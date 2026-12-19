# semiMerged3Mu 사용법

`2 resolved muons + 1 merged muon + MET` 채널의 이벤트 선택, ROOT 히스토그램 생성, 데이터/MC 비교 플롯을 만드는 디렉토리입니다. CMSSW 실행 대신 LCG_104의 PyROOT/RDataFrame을 사용합니다.

아래 명령은 별도 설명이 없으면 이 README가 있는 `semiMerged3Mu` 디렉토리에서 실행합니다.

## 파일 구성

| 경로 | 역할 |
| --- | --- |
| `cuts.py` | 선택 컷, 트리거, BDT 기준, 영역, blinding 설정 |
| `Selection3Mu.h` | 이벤트 선택과 후보 배정, 물리량 계산 |
| `analyze.py` | 분석 진입점, 히스토그램 변수 및 binning |
| `plot.py` | 플롯 및 cutflow/variant 수율 표 생성 |
| `condor/submit.sh`, `condor/submit.sub` | HTCondor 작업 제출 |
| `condor/out/<dataset>/` | 작업별 ROOT 결과 |
| `condor/out/<dataset>.root` | 데이터셋별 병합 ROOT 결과 |
| `condor/logs/` | 작업별 표준 출력, 오류, Condor 로그 |
| `../common/` | 공통 분석/플롯 코드와 배치 스크립트 |
| `../common/samples.yaml` | 샘플, luminosity, cross section, 표시할 신호 |

## 환경 설정

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_104/x86_64-el9-gcc11-opt/setup.sh
unset DISPLAY
```

## 로컬 분석

```bash
python3 analyze.py \
  --dataset Muon_D \
  --input ../common/condor/filelists/Muon_D.txt \
  --maxFiles 2 \
  --out results/test.root
```

- `--dataset`: 필수. `samples.yaml`에 등록된 데이터셋 이름.
- `--input`: 필수. ROOT 파일 하나 또는 ROOT 파일 목록 `.txt`.
- `--out`: 필수. 출력 ROOT 파일 경로. 상위 디렉토리는 자동 생성하며, 같은 파일이 있으면 덮어씁니다.
- `--maxFiles`: 처리할 파일 수. 기본값 `-1`은 전체 파일입니다.
- `--threads`: 기본값 1. 2 이상이면 ROOT implicit multithreading을 사용합니다.

## Condor 제출

**`submit.sh`는 기존 `condor/out/`과 `condor/logs/`를 삭제합니다. 필요한 결과는 먼저 다른 위치에 보관하세요.**

```bash
cd condor
./submit.sh
cd ..
```

공통 `../common/condor/jobs.txt`에 있는 dataset/chunk 조합마다 작업을 제출합니다. 현재 proxy 경로는 `condor/submit.sub`의 `/u/user/eoyun/proxy.cert`입니다.

작업이 대기 중일 때 소스나 설정을 수정하지 마세요. 입력 소스는 각 작업이 시작될 때 복사됩니다.

ntuple production을 바꿀 때만 `../common/condor/build_filelists.sh`로 파일 목록을 다시 생성합니다. 이 스크립트는 다른 채널도 공유하는 `filelists/`, `chunks/`, `jobs.txt`를 재생성합니다.

## ROOT 결과 병합

모든 작업이 정상 종료하고 출력 파일이 도착한 뒤 실행합니다.

```bash
cd condor
../../common/condor/merge.sh > merge.log 2>&1
cd ..
```

현재 디렉토리에서 이동 없이 실행하는 동등한 명령:

```bash
../common/condor/merge.sh condor > condor/merge.log 2>&1
```

`merge.sh`는 LCG 환경을 자동 설정하고 데이터셋별로 `hadd`를 실행합니다.

```text
입력: condor/out/Muon_D/Muon_D_*.root
출력: condor/out/Muon_D.root
```

- `jobs.txt`의 예상 chunk 수와 실제 ROOT 파일 수가 다르면 `MISSING: ...`을 출력하고 해당 데이터셋을 건너뜁니다.
- 기존 병합 ROOT 파일은 덮어씁니다.
- 파일 수 검사는 파일 내용이나 정확한 chunk 이름의 검증은 아닙니다. `hadd -k`는 손상된 입력을 건너뛸 수 있으므로 병합 로그도 확인하세요.
- 첫 인자는 `out/`을 포함하는 부모 디렉토리입니다. 임의의 출력 폴더 이름을 지정하는 옵션은 아닙니다.

## 플롯 생성

위 환경 설정을 적용한 셸에서:

```bash
python3 plot.py --indir condor/out --outdir plots_new > plot_new.log 2>&1
```

- `--indir`: 데이터셋별 병합 ROOT 파일이 있는 디렉토리. 기본값 `condor/out`.
- `--outdir`: 플롯 저장 디렉토리. 기본값 `plots`.
- `<outdir>/<selection>/`에 PDF와 PNG, 선형 축과 로그 축 그림을 생성합니다.
- cutflow와 variant 수율 표는 표준 출력으로 나오므로 위처럼 로그에 저장할 수 있습니다.
- 같은 출력 경로로 재실행하면 해당 그림들을 덮어씁니다.

## 출력 경로 변경

로컬 분석은 `--out`, 플롯은 `--outdir`로 지정합니다. Condor 제출에는 출력 폴더를 받는 인자가 없고 `out/`으로 고정되어 있습니다. Condor 출력 구조를 변경하려면 `submit.sh`, `submit.sub`의 `transfer_output_remaps`, 병합 스크립트의 경로를 함께 맞춰야 합니다.

## 선택 영역과 결과 해석

- `pair`: resolved pair 선택 통과, MET 컷 이전 단계. blinding이 켜져 있으면 최종 SR 이벤트를 제외합니다.
- `met`: MET 컷까지 통과. blinding이 켜져 있으면 SR을 제외합니다.
- SR: `|dphi(MM, MET)| < 0.3`.
- CR: `0.3 <= |dphi(MM, MET)| < 0.6`.
- SB: `|dphi(MM, MET)| >= 0.6`.
- `_ID`: merged-muon BDT score > 0.633.
- `_Rpt`: `0.5 < pT(3mu)/MET < 1.5`.
- `_ID_Rpt`: 두 조건 모두 적용.
- `BLIND_SR=True`이면 SR 데이터는 histogram/cutflow 생성 전에 제거됩니다. 비교용 MC에서도 SR을 제외하며, `pairAll`, `metAll`, `SR`은 MC/신호용으로 생성합니다.

MC는 분석 단계에서 `genWeight`, 플롯 단계에서 `xsec * lumi / sumGenWeights`로 정규화합니다. 신호 단면적 및 표시 배율은 `samples.yaml`을 확인하세요.

컷을 바꾸면 **분석 → 병합 → 플롯**을 다시 수행해야 합니다. `plot.py`는 저장된 히스토그램을 다시 그릴 뿐 이벤트 선택을 다시 적용하지 않습니다. ROOT 파일의 `cuts` 객체에 분석 당시 설정이 JSON으로 저장됩니다.

## 2026-12-01 확인한 기존/새 결과 차이

`condor/out_261129_beforedbg/`와 `condor/out/`의 병합 ROOT 44개를 비교했으며, 저장된 설정 차이는 다음 두 항목입니다. `sumGenWeights`는 모두 같습니다.

| 설정 | 이전 결과 (`plots`) | 새 결과 (`plots_new`) |
| --- | ---: | ---: |
| `M3MU_MIN` | 50 GeV | 0 GeV |
| `PAIR_DR_MAX` | 0.3 | 1.0 |
| `pair/mPair` 데이터 수 | 87 | 241 |

현재 `analyze.py`의 `pairDR` 히스토그램 범위는 여전히 0–0.3입니다. 새 결과의 데이터 241개 중 96개만 이 범위에 있고 145개는 overflow에 있습니다. 플롯 범례의 수율은 overflow를 제외합니다. 전체 선택 범위를 보려면 binning을 바꾸고 분석부터 다시 실행해야 합니다.
