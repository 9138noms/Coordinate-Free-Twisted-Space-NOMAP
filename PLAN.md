# NOMAP — PLAN (이 프로젝트의 진실 원본)

> NOMS-LAB 공유 폴더, 4채팅 격리. 이 PLAN.md가 NOMAP 상태의 단일 진실원본.
> 코드 = `C:\Users\yuulf\Desktop\NOMS-LAB-C\NOMAP\`, 큰 출력 = `D:\NOMS-LAB-D\NOMAP\`.

## 질문
현실 규칙(유클리드)이 뒤틀린 곳(백룸/Tier 6)에서 안에 있는 존재가 자기 좌표를
특정할 수 있는가. 명제: 전역 좌표는 못 매겨도 "얼마나·어떻게 뒤틀렸나"는 측정
가능, 더 나아가 **좌표가 안 깔리는 정도(모순) 자체가 측정값**.

## 방법
좌표 절대 안 씀. 공간 = 그래프, 각 edge가 국소 강체운동(SE2/SE3)만 들고 있음.
자 = 닫힌 루프 홀로노미가 항등원에서 벗어난 양 = 비현실도.

## 상태 (2026-06-16)
### ✅ Tier 0~5 자 검증 (`demo.py`, ALL PASS)
- T0 평면=0 / T2 원뿔=회전결손 / T3 비가환=SE(3) 교환자 0.1188(SE2엔 원리상 불가)
- T4 웜홀(입구 프레임 불일치가 판정) / 단방향(왕복 None·게이지 교훈) / 순환피복(n은 위상)
- T5 비가향(뫼비우스)=홀로노미 det -1, 좌표계 자체 붕괴

### ✅ 방향 2 — 어둠 속 탐침 (`probe.py`, 8/8 블라인드)
미지 공간 던져넣고 국소만 감지 → 스패닝트리 프레임적분 + 루프닫힘 잔차로 분류.
태그: FLAT / ROT_HOLONOMY / TRANS_HOLONOMY / NONPLANAR / ONEWAY / COVER / NONORIENT.
판정 순서 교훈 3개: ①반사(det<0)는 평탄처럼 보임 → 방향성 먼저 ②회전결손 게이지불변·
병진은 회전≠0이면 쓰레기 → 회전 먼저 ③프레임충돌은 연결 평탄할때만 피복.

### ✅ B-step 2 — 국소화 (probe에 통합)
최단 홀로노미 사이클 길이로 결함 위치/성격: 원뿔=LOCAL(3-사이클, 점결함) /
웜홀·뫼비우스=NON-LOCAL(긴 루프=위상결함) / 단방향=정확한 깨진 edge.

### ✅ 시각화 (공개 1호 산출물) — `viz.py`
"루프 한 바퀴 돌고 오면 프레임이 어떻게 변하나" 6패널 (heading=빨강 실선, 왼손
=파랑 점선, 루프 전=회색). flat 닫힘 / 원뿔 34° 회전 / 뫼비우스 왼손 뒤집힘 /
웜홀 변위 / 피복 나선(sheet) / 단방향 X. 각 캡션=블라인드 탐침이 읽은 것.
출력: `D:\NOMS-LAB-D\NOMAP\outputs\holonomy.png`.

### ✅ Tier 6 (백룸, 최종 목적지) — `tier6.py`, ALL PASS
**일관성 붕괴 = 연결이 더 이상 고정 아님 → 비현실도가 *숫자에서 통계로* 변신.**
같은 루프를 K번 반복측정한 *비재현성의 모양*이 측정값. 4붕괴모드 구분:
- **NONDETERMINISTIC** (ctx.rng): i.i.d. 산포, var=j·σ² (mean=j·μ). 같은 문 매번 다름.
- **TIME-VARYING** (ctx.clock): 결정론적 드리프트, 법칙 θ₀+c·t (slope=c=0.05 정확).
- **OBSERVER-COUPLED** (ctx.visit): 측정이 공간 바꿈. **시계 고정 재측정**이 판별자
  (드리프트=평평, 관찰자=계속 오름, slope=δ).
- **CONTRADICTORY** (정적 과결정): 기약 잔차 R*>0, **회전+병진 양채널**(회전만 보면
  병진 모순 놓침). 정직 라벨="순간 과결정"(동적 4클로즈 중 (i)만 충족, 논쟁됨).
- **대조군**: 고정 원뿔 var=1.2e-32 → STABLE, 오발 안 함.
- **프레임 확장**: Space에 동적 edge(callable T(ctx)) + Ctx(rng/clock/visit) + 다중edge
  + frozen 시계. Tier 0~5 고정 edge는 byte 단위 그대로(회귀 0).
- **답**: 백룸에선 좌표는커녕 *edge 값 하나*도 못 박음 — 근데 그 *실패의 법칙*
  (분포/드리프트/백액션/잔차)은 측정·구분 가능. σ=c=δ=gap=0이면 전부 Tier-2로 붕괴.

## 다음
- (정밀화) 약효과 경계(약한 드리프트/AR(1))는 UNRESOLVED로 — 효과크기 CI 보고.
- (병행) Tier 5 나머지: 프랙탈(비정수 차원, 별도 측정), 다가성 심화.
- (공개) Tier 6까지 포함한 글/시각화 — 출발 질문의 *답*을 공유 형태로.

## 파일맵
- `se2.py` SE(2)+SE(3)+반사, 합성·역·홀로노미 벗어남·방향성(orient)
- `space.py` 좌표 없는 공간, edge reverse 3모드 + **동적 edge(callable T(ctx))·Ctx·다중edge**
- `ruler.py` 홀로노미·교환자·왕복결손·도달성·피복귀환 + **Tier6 드라이버(repeat/held_clock/
  clock_series/frame_fit_residual)**
- `builders.py` flat_grid·cone·noncommute·wormhole·one-way·cover·mobius + **Tier6 6종**
- `demo.py` Tier 0~5 self-validating
- `probe.py` 어둠 속 탐침 + 국소화 (블라인드 분류)
- `tier6.py` **Tier 6 통합 탐지기+분류기(4붕괴모드)+self-validating 데모**
- `viz.py` 시각화 (→ D\outputs\holonomy.png)
- `README.md` 개요·티어·교훈

## 방법론 철칙
새 Tier는 *짜기 전에* Workflow로 미분기하·위상 2렌즈 적대적 검증 후 구현
(웜홀·단방향에서 실제 오류 잡은 전례). 모든 결과는 ground-truth self-validating.
