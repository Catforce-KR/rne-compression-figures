# RnE 맞물림 구조 압축 단면 생성 코드

사방사선, H형 브리지, RevI의 축방향 수직응력 단면 PNG 세 장을 재현합니다.

| 출력 파일 | 단면 | 색으로 표시한 응력 |
|---|---|---|
| `01A_Diagonal_Compression.png` | X–Z, Y = −3.5 mm | $|\sigma_{zz}|$ |
| `04_H_Bridge_Compression.png` | Y–Z, X = 16.9 mm | $|\sigma_{zz}|$ |
| `07_RevI_Lengthwise_Compression.png` | X–Y, Z = 10.4 mm | $|\sigma_{yy}|$ |

공통 출력은 1820 × 760 px이며, Turbo 색상표의 범위는 0–100 MPa입니다. H형 브리지에서 회색은 단면의 위치를 알 수 있도록 형상만 표시한 부품입니다.

## 바로 그림 만들기

`cases/` 폴더가 없다면 이 폴더에서 `reproduction-data.zip`을 한 번 풀어 주세요. 결과 필드 `fields.vtu`를 포함하므로 ParaView 5.13.2의 `pvpython`으로 바로 렌더링할 수 있습니다.

```sh
pvpython render_sections.py
```

PNG는 `figures/`에 저장됩니다. 필요한 경우 `--cases-dir`과 `--output-dir`로 위치를 지정할 수 있습니다. 이번 세 첨부본과의 바이트 비교는 원래 그림을 생성한 ParaView 5.13.2 환경에서 수행했습니다. 운영체제, 글꼴 및 그래픽 환경에 따라 렌더링의 세부 픽셀은 달라질 수 있습니다.

## 계산과 메시 다시 만들기

`cases/`에는 원본 `compression.inp`와 `mesh.npz`, `model.json`도 있습니다. 같은 유한요소 입력으로 CalculiX 2.20부터 다시 실행하려면 `cases/`를 `replay-cases/`로 복사한 후 다음 명령을 실행합니다. 변환에는 NumPy와 VTK가 필요합니다.

```sh
python read_results.py --cases-dir replay-cases --ccx ccx
pvpython render_sections.py --cases-dir replay-cases --output-dir replay-figures
```

STEP부터 다시 시작할 때에는 [원본 STEP 저장소](https://github.com/Catforce-KR/rne-interlocking-cad)의 세 파일을 같은 폴더에 둡니다. `step_to_brep.py`는 FreeCAD 모듈을 불러올 수 있는 Python으로 실행합니다. 아래 예시는 Debian의 FreeCAD 모듈 경로를 사용합니다. `make_decks.py`에는 Gmsh 4.13.1과 NumPy가 필요합니다.

```sh
PYTHONPATH=/usr/lib/freecad-python3/lib /usr/bin/python3 step_to_brep.py --step-dir /path/to/step-files
python make_decks.py
python read_results.py --ccx ccx
pvpython render_sections.py --cases-dir rebuilt-cases --output-dir rebuilt-figures
```

새로 생성한 메시의 노드 배치와 결과는 Gmsh 버전이나 실행 환경에 따라 달라질 수 있습니다. 첨부 그림과 같은 결과 필드를 사용하려면 포함된 `cases/`에서 렌더링하면 됩니다.

## 해석 조건

- Ti-6Al-4V를 등방성 선형 탄성체로 가정했습니다. 탄성계수는 110 GPa, 포아송비는 0.33입니다.
- 사방사선과 H형 브리지는 위에서 아래로 가압했습니다. 지정 변위는 각각 −0.001 mm와 −0.010 mm입니다.
- RevI는 끝면 간극 0.25 mm가 닫힌 상태에서 안쪽 부품을 바깥 부품의 막힌 쪽(+Y)으로 0.012 mm 더 밀었습니다. 바깥 부품의 두 팔 끝을 지지했습니다.
- 하중 전달면에 마찰 없는 면대면 접촉을 적용했습니다. 그림은 이 조건에서 계산한 가압축 응력의 크기입니다.
