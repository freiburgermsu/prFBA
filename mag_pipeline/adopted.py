"""Which salterns run is current: the cut-over table and its resolver.

Andrew approved the refine-first merge (2026-12-26, 10:44 PM CST) and on 2026-12-30 (7:07 PM CST) the follow-ups,
among them "how the 38 refine-first merged runs replace the current production runs". The plan, declared before any
of this was written, is analysis/cutover_2026-12-30/PLAN.md. In short:

* 38 samples: runs/salterns_rf/<S>.rf_merged (the refine-first merge); SF2_C_D1, which gains no genome:
  production's runs/salterns_all/SF2_C_D1.combined_031.
* Nothing is moved, renamed or deleted. Builders (rfmerge.py, tools/rf_*.sh, refine_lane.sh) keep reading production's
  runs, and novel_db.py keeps its default until Andrew answers the plan's Q1.
* Each row pins the sha256 of three files as they were after the read-tie fix of 2026-12-29
  (analysis/read_tie_2026-12-29/after_manifests and sf2_c_d1_after). verify() fails if any of them changed, which is
  how a relaunch into one of these folders would show up (the plan's hazard: QC stamps do not record the CheckM2
  recipe, so no refine, step-6 or pool relaunch goes into these folders until Andrew decides on the rescore).

The table lives in this module, not in a data file, so that code snapshots and the FF code copy (*.py and tools/)
carry it. analysis/cutover_2026-12-30/make_table.py writes the rows between the TABLE markers and refuses to write
them unless every fingerprint equals the post-read-tie manifests and every count equals per_sample_totals.tsv.

    python -m mag_pipeline adopted list
    python -m mag_pipeline adopted verify
"""
from __future__ import annotations

import hashlib
import json
import os

PKG = os.path.dirname(os.path.abspath(__file__))
PLAN = "analysis/cutover_2026-12-30/PLAN.md"
#: the files whose sha256 each row pins, relative to the run folder
PINNED = ("final/manifest.json", "final/refine_summary.tsv", "pool/manifest.json")
#: pool totals over the 39 runs (per_sample_totals.tsv; reproduced by the rescore harness, criterion C0)
TOTALS = {"pool_mags": 1316, "pool_mags_hq": 514, "pooled": 7, "pooled_hq": 0}
COUNT_KEYS = tuple(TOTALS)

# BEGIN TABLE (written by analysis/cutover_2026-12-30/make_table.py; do not edit by hand)
ADOPTED = (
    {'sample': 'R1_A_D1', 'run': 'runs/salterns_rf/R1_A_D1.rf_merged', 'kind': 'rf_merged', 'pool_mags': 74, 'pool_mags_hq': 28, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '6b5439b337e1feb5d53e8aae3a90aa684fb9ee916502b8c86dd1c3a0bcf989ba', 'final/refine_summary.tsv': 'a6d29414f3ccded34059b9d1631e40aa88b7ece071e016f23b2d1bc27afa4128', 'pool/manifest.json': '70afdcf14e847d502090c58e25ff3fa5f3c05cdaf0f8a5bf217d0ea743846166'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R1_A_D1.tsv.gz'},
    {'sample': 'R1_A_D2', 'run': 'runs/salterns_rf/R1_A_D2.rf_merged', 'kind': 'rf_merged', 'pool_mags': 68, 'pool_mags_hq': 39, 'pooled': 1, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'cfd082f5db9517a280455ff1bb048109362bfb23ba43f41d007290f1f2f3fd6e', 'final/refine_summary.tsv': '14ae5fb710416257a48a54355234b3f411958f96c4278bc8c4232992c9d3d31c', 'pool/manifest.json': 'c0cce9f05709aaa06ef377907fba8878a8fe089a3cdc42d1bee33f72dd1963a2'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R1_A_D2.tsv.gz'},
    {'sample': 'R1_A_H2O', 'run': 'runs/salterns_rf/R1_A_H2O.rf_merged', 'kind': 'rf_merged', 'pool_mags': 14, 'pool_mags_hq': 4, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'ffcb6ea08c24f531b5af1ec0eb8b62ba4c626e06e8bcbcdc784fed49ebc5e99e', 'final/refine_summary.tsv': '097844ac7bdf06afb0583ef8198aae099f4f0476f5bf519c1f8e82f29a74672d', 'pool/manifest.json': '68cc62e2519aae101827e12a9d77c2dd1b0856e013e7051e40846cdfa5952f13'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R1_A_H2O.tsv.gz'},
    {'sample': 'R1_B_D1', 'run': 'runs/salterns_rf/R1_B_D1.rf_merged', 'kind': 'rf_merged', 'pool_mags': 64, 'pool_mags_hq': 36, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'e282297f5f40c5e37e354f34bc18d993de9d6e81e60dd58f016e989ccf6c8a8a', 'final/refine_summary.tsv': '1379cfa046bfea97d64a6f80d4884e2486b25055ab5da108ddf854fae6a32734', 'pool/manifest.json': '9b314b966a53b4d67da26b4f5b3dd9f5294d2a51902075213ad13bae7b4fd12b'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R1_B_D1.tsv.gz'},
    {'sample': 'R1_B_D2', 'run': 'runs/salterns_rf/R1_B_D2.rf_merged', 'kind': 'rf_merged', 'pool_mags': 67, 'pool_mags_hq': 35, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'ae71467c7e4318a53c735a27bf2e14bf50c88b53d6738dc3572c4afdd629756d', 'final/refine_summary.tsv': '0f9417f2ebd0acd766f5003ed09c67363df37e5ba9acd4952aa9150b2f8a7e6f', 'pool/manifest.json': 'd2d26a62edd186503b8d7ff0550440c710252a654019fc41d4107ab984f5deb1'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R1_B_D2.tsv.gz'},
    {'sample': 'R1_B_H2O', 'run': 'runs/salterns_rf/R1_B_H2O.rf_merged', 'kind': 'rf_merged', 'pool_mags': 23, 'pool_mags_hq': 5, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'c142394de2c019d52fdfe548ba385ad17b412e53761f96e0be0608e44cd25c77', 'final/refine_summary.tsv': 'dfd6ea3c063516a10d346b3c07d68dad059e359cc7ab04a5a792e9ccbe4e0a1a', 'pool/manifest.json': 'a14ae5442d906af3002307344ca1929dc5dcdbdba6264f79e304462a1754613c'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R1_B_H2O.tsv.gz'},
    {'sample': 'R1_C_D1', 'run': 'runs/salterns_rf/R1_C_D1.rf_merged', 'kind': 'rf_merged', 'pool_mags': 47, 'pool_mags_hq': 23, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '0b6ba1f8c843db27a17d55ca2a157f5ba0154b1f10f36817ebda5f21b0b10c1d', 'final/refine_summary.tsv': '2bb53cee89eb83fdff63345aee2265218a5f5dbad19a60fc2340d18f4cddb2dc', 'pool/manifest.json': 'ec9387f423bb5a8f8adf455186481d8eb9b998355244207d394fc78b3f13b781'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R1_C_D1.tsv.gz'},
    {'sample': 'R1_C_D2', 'run': 'runs/salterns_rf/R1_C_D2.rf_merged', 'kind': 'rf_merged', 'pool_mags': 43, 'pool_mags_hq': 20, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '70ace33a53335af1ed92ee255bb40b2c708fdd2cdaad866c8ad360a9f03726ff', 'final/refine_summary.tsv': 'a78ec0a64b6dbcf818ac9d92c6ea49da2a02a1974383f197fb619c9f743ffc71', 'pool/manifest.json': '8303f871fc65bbb7441e9a376f2f2161da367dcee34411de986d0bb79a4b148a'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R1_C_D2.tsv.gz'},
    {'sample': 'R1_C_H2O', 'run': 'runs/salterns_rf/R1_C_H2O.rf_merged', 'kind': 'rf_merged', 'pool_mags': 30, 'pool_mags_hq': 8, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'c157700bbf60068e30119867d8a3d0238606527768c9d5fb9d57111762e103ea', 'final/refine_summary.tsv': 'bd16ede3402f6faecba1b3f5bb4320aeea26d12482083b5a0da185ac59236a9c', 'pool/manifest.json': '592c3227ab50a967ed28b8835b094bf576a3b2ba356413d44ed44241662cb3f3'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R1_C_H2O.tsv.gz'},
    {'sample': 'R2A_A_D1', 'run': 'runs/salterns_rf/R2A_A_D1.rf_merged', 'kind': 'rf_merged', 'pool_mags': 22, 'pool_mags_hq': 7, 'pooled': 2, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'bffc089d159a44c2464a6ab734b12b7aea6757fb9413e19fc7625b30143dc3a4', 'final/refine_summary.tsv': 'f8f2fdfceb677c35db6064b5ae3b823433c14046e000159f5a00f10c2f500d35', 'pool/manifest.json': '46e974866464d5731129d9ab198d224e31f9c7ded2ff540d24cbe9230094824c'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2A_A_D1.tsv.gz'},
    {'sample': 'R2A_A_D2', 'run': 'runs/salterns_rf/R2A_A_D2.rf_merged', 'kind': 'rf_merged', 'pool_mags': 21, 'pool_mags_hq': 8, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '398365a3db667806facdcbd97b614228fe2fbf29c0ff0b9333e3ca4b722b8ed7', 'final/refine_summary.tsv': '59942dbd15032b67f8d11967aa7f638ff0f9eef0708fba67c6e8dca7399fde71', 'pool/manifest.json': 'e102ac20f6017c2a0f5fe1181a0d9af6fd8100c6439758fae81e17fd87aa41a9'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2A_A_D2.tsv.gz'},
    {'sample': 'R2A_A_H2O', 'run': 'runs/salterns_rf/R2A_A_H2O.rf_merged', 'kind': 'rf_merged', 'pool_mags': 27, 'pool_mags_hq': 8, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'e7d351bec76db3e52d1b28b87b8e0f704231280b46434ab578b4a108571faed3', 'final/refine_summary.tsv': '1c09309a3954ffe878a722886efc48103f93da7ffb44b1309c1cc4474ba20863', 'pool/manifest.json': '61e794f563bdd8cc1b0de7f6c4d0ba3e3a45697aed595a214221cbf95008277a'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2A_A_H2O.tsv.gz'},
    {'sample': 'R2A_B_D1', 'run': 'runs/salterns_rf/R2A_B_D1.rf_merged', 'kind': 'rf_merged', 'pool_mags': 8, 'pool_mags_hq': 1, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'ae213935f7f7c1089991cc4474372454e6980134085e2a97aa26be8d0cd074ec', 'final/refine_summary.tsv': 'e59773ef32e1c67aca76057a9b0ce5d99f713ec790403854b3ea7fdfe4836d3a', 'pool/manifest.json': 'c69e41fbf1b1f3d345b655b5165f9d7c1e35319307dbc1d9f2b1409c5988f6f4'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2A_B_D1.tsv.gz'},
    {'sample': 'R2A_B_D2', 'run': 'runs/salterns_rf/R2A_B_D2.rf_merged', 'kind': 'rf_merged', 'pool_mags': 22, 'pool_mags_hq': 4, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '4314e3f3c2b543f8704556959285812b3781c03a31abeacf530f767baa2591f7', 'final/refine_summary.tsv': '8ab6cc5b9a8f62c62ec695eff25265d94eb07a39c933d211f594cb57b219161f', 'pool/manifest.json': '0a72e57aced4cc28df356efdd4c9f297eed27536cc0d5080bafcc49aac7e89f3'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2A_B_D2.tsv.gz'},
    {'sample': 'R2A_B_H2O', 'run': 'runs/salterns_rf/R2A_B_H2O.rf_merged', 'kind': 'rf_merged', 'pool_mags': 21, 'pool_mags_hq': 9, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'e3de7869051390f8cf3a2d90d7b0a199c78af2819583442db6b93e63f1ca91c9', 'final/refine_summary.tsv': 'ffe877051173ddc7faae4b11adc923cabea7576113b6ba7dba3980a8f90c0ec5', 'pool/manifest.json': 'a333cea13196d4a025019e15378e9246b4c607ed48b18cdd1568a5763e66349e'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2A_B_H2O.tsv.gz'},
    {'sample': 'R2A_C_D1', 'run': 'runs/salterns_rf/R2A_C_D1.rf_merged', 'kind': 'rf_merged', 'pool_mags': 27, 'pool_mags_hq': 9, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'bdeea012038c4833b995b5139f9dfe33810495ba1747e395595dcfce5714e7ca', 'final/refine_summary.tsv': '6ca916d45e542bf719bebf8f787ce26af1e409ad9b3a4c0b56e47a0300b093c0', 'pool/manifest.json': '560fda5d3ae25781f9ba2ad904635e3f911004fc109731b05015bb73e689718c'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2A_C_D1.tsv.gz'},
    {'sample': 'R2A_C_D2', 'run': 'runs/salterns_rf/R2A_C_D2.rf_merged', 'kind': 'rf_merged', 'pool_mags': 47, 'pool_mags_hq': 18, 'pooled': 1, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'dd1adcabcf1fe403a5e06ec63a33a5feb487f089342b0d8bee5ff607a2f6c9df', 'final/refine_summary.tsv': 'c9d89a9909e5e4eedb567b8b7c30268eb45511d848aaef1c50c6051975d1fa3f', 'pool/manifest.json': '375817f8651012054793a8552b5844851dc843f6b8dfad909ea8421a755b6948'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2A_C_D2.tsv.gz'},
    {'sample': 'R2A_C_H2O', 'run': 'runs/salterns_rf/R2A_C_H2O.rf_merged', 'kind': 'rf_merged', 'pool_mags': 18, 'pool_mags_hq': 7, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '227abaa04df4644fc2846bb963ea149e7644cb4edb36f097d721f971fd9af1f5', 'final/refine_summary.tsv': 'fd8a74fa95cea3a3a57c33a99f66aece5c0dd3779544c292bd817c3e812cb94d', 'pool/manifest.json': 'f28a250af97b7793a54ed210dd2039aefd2a4c3df89d0285c26d0bd013f3e85a'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2A_C_H2O.tsv.gz'},
    {'sample': 'R2_A_D1', 'run': 'runs/salterns_rf/R2_A_D1.rf_merged', 'kind': 'rf_merged', 'pool_mags': 76, 'pool_mags_hq': 29, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '9fcbbc37f9fe5ec2c61eda8a1e1adfeca0f730721a17e95e95dbb36811282cb4', 'final/refine_summary.tsv': '4bb5ec2de4c45916b9574fdb7e67b6316362321a2a61e0deefa15d475e58544e', 'pool/manifest.json': '733eec1cbf598f49d8754a8a85d60a2d18f62dacc28fa12180958ddf498ace62'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2_A_D1.tsv.gz'},
    {'sample': 'R2_A_D2', 'run': 'runs/salterns_rf/R2_A_D2.rf_merged', 'kind': 'rf_merged', 'pool_mags': 31, 'pool_mags_hq': 6, 'pooled': 1, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '656ce16b8314079200a2d51d5586da252b84037c15e8676453664a9a56479aa8', 'final/refine_summary.tsv': 'ac155f88c540d18cab488aec4fed01db85770a789761bdd8e0d440e3b14f1357', 'pool/manifest.json': '25109d64ec7e782ef73645458d715c0d934eb4390c6632518bc3d344caf21333'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2_A_D2.tsv.gz'},
    {'sample': 'R2_A_H2O', 'run': 'runs/salterns_rf/R2_A_H2O.rf_merged', 'kind': 'rf_merged', 'pool_mags': 26, 'pool_mags_hq': 10, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '07935dd6a5a48fa514413ce1de9d2757ce4de983f67a7fed5aedd3d33f8fe5b5', 'final/refine_summary.tsv': '36ad991422a27d3bab9b0acd921039f686522beeb77529927045c547e52e36dd', 'pool/manifest.json': '563181dbdd53abbd208c92d990b7b881f390d3dcdae303056b6672118fc53342'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2_A_H2O.tsv.gz'},
    {'sample': 'R2_B_D1', 'run': 'runs/salterns_rf/R2_B_D1.rf_merged', 'kind': 'rf_merged', 'pool_mags': 46, 'pool_mags_hq': 16, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'd7660e5965d047f5cc9d880409a0a0c7016363a9411f4d3e7a7cc2c8dfc4f33f', 'final/refine_summary.tsv': 'fb1447605bb9e2cc442cc3b4a2d16143a7d55ba01c4fe9a868647947362bdb58', 'pool/manifest.json': '7d651d3249ca4fd581db4e9b573c42fbab63a34bf2d4ea545733611763c6de93'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2_B_D1.tsv.gz'},
    {'sample': 'R2_B_D2', 'run': 'runs/salterns_rf/R2_B_D2.rf_merged', 'kind': 'rf_merged', 'pool_mags': 89, 'pool_mags_hq': 35, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'a4d5d2c4dfa4fff34c0a017fdf729e6fb8a7e6343ed4bbd5a29abf3a7e9f9f8f', 'final/refine_summary.tsv': '6828471ea8a927c918172bdaa0dc275e02ac09fa4d1a86a89f26a69ffa510488', 'pool/manifest.json': '7df99f9964165f79557879f7865f442e82fb6d7600cc661fcb95e519b0dc3cd0'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2_B_D2.tsv.gz'},
    {'sample': 'R2_B_H2O', 'run': 'runs/salterns_rf/R2_B_H2O.rf_merged', 'kind': 'rf_merged', 'pool_mags': 24, 'pool_mags_hq': 7, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'ae4568111ee40f76c92a0289539821ca00a7e5bb4d7c84e6a566b0046a5ae900', 'final/refine_summary.tsv': '277fb113f6e08d35e159206a90a836e23edaa4ebbc03dccd09313d8ad9db8182', 'pool/manifest.json': 'bdfc67feac17292a5a212c57578a5532a0f3a20bc75e7d5a1f2356bb91302e94'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2_B_H2O.tsv.gz'},
    {'sample': 'R2_C_D1', 'run': 'runs/salterns_rf/R2_C_D1.rf_merged', 'kind': 'rf_merged', 'pool_mags': 62, 'pool_mags_hq': 23, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '6ba7c2d3fd6bb534bdb2a52b3fe9d44f93ea63db8a4563f7cee6c94958799f6d', 'final/refine_summary.tsv': 'c7150504f16d64dc2b1acae499d8d4ab7915ffc1f013934201fbeb5b79361070', 'pool/manifest.json': 'ccec373f1f792a8abefdb7d905ce64405daffbd2da7e2d83020ab5c2e4d9c426'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2_C_D1.tsv.gz'},
    {'sample': 'R2_C_D2', 'run': 'runs/salterns_rf/R2_C_D2.rf_merged', 'kind': 'rf_merged', 'pool_mags': 43, 'pool_mags_hq': 17, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '311797841d509b7de6d915bdfa69ddc8f10e0000caf4e35178b925f2ceb67059', 'final/refine_summary.tsv': '6ebfe520acb5f5c67f7e45d1159d759b565ae6be70d38da59be47b6dec2c95ca', 'pool/manifest.json': '9096deaae51ad09bf254a719c21b0087555f6c81006d657121159bb7f221d8a9'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2_C_D2.tsv.gz'},
    {'sample': 'R2_C_H2O', 'run': 'runs/salterns_rf/R2_C_H2O.rf_merged', 'kind': 'rf_merged', 'pool_mags': 22, 'pool_mags_hq': 9, 'pooled': 1, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '37bcf1fc76b182a79ae52bc1d25076de73ea100edc3e742b6b4efdc859f2fa8a', 'final/refine_summary.tsv': 'ea36338bb8e4151b50efddcd9afc6c79ec3a40084d4f02ac4c75f6a829feed6a', 'pool/manifest.json': '0526e49d7b47d7ca89b683b79ab2fba599a0fbd11c0dc7d9bfb061ff124e389f'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2_C_H2O.tsv.gz'},
    {'sample': 'R2_restored_C_black', 'run': 'runs/salterns_rf/R2_restored_C_black.rf_merged', 'kind': 'rf_merged', 'pool_mags': 54, 'pool_mags_hq': 23, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'cca0f8c694c2eb0159f5cd7a71519542ade6ec7779d4e34be1eaa8dcab0029e7', 'final/refine_summary.tsv': '1e0b422a00f307410f2b18ec9d3d556862e14221de89c37656414ecaecf3e5c5', 'pool/manifest.json': '98da6ad883cbac17114424af8a2436de7fe1c3da60add00000f1489aa7262e17'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2_restored_C_black.tsv.gz'},
    {'sample': 'R2_restored_D_shore', 'run': 'runs/salterns_rf/R2_restored_D_shore.rf_merged', 'kind': 'rf_merged', 'pool_mags': 32, 'pool_mags_hq': 14, 'pooled': 1, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'fd63b428ea6afce119d9c02c45ae9e1f2e5893ad498c03b466787d57108f636b', 'final/refine_summary.tsv': '10b5f34cfba0c187114d333740fd58736283bc344af8dcae285016e856c39953', 'pool/manifest.json': 'f046226bf69b43af1c1ec4f99d93c5799cd0d18e4afb5d9f5fb3770d70c26ead'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2_restored_D_shore.tsv.gz'},
    {'sample': 'R2_restored_H2O', 'run': 'runs/salterns_rf/R2_restored_H2O.rf_merged', 'kind': 'rf_merged', 'pool_mags': 6, 'pool_mags_hq': 0, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '6f8922f14040bb40b897a1b89c27595e03f1b8b236174dd275e1dc1c5a8e3b6f', 'final/refine_summary.tsv': '480e1ea34c4c610769d14c1cfe3a71689d5859ee5b0c82b871a64cca3482f838', 'pool/manifest.json': '3be7a9cbb9dee825f06f3a84cd6016a048c853797f95ae5c6671ef349714a359'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/R2_restored_H2O.tsv.gz'},
    {'sample': 'SF2_A_D1', 'run': 'runs/salterns_rf/SF2_A_D1.rf_merged', 'kind': 'rf_merged', 'pool_mags': 7, 'pool_mags_hq': 3, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '70dc93ad01dd4f65afd4e25126056c899424c16943ddc7bfd18de1a98daad877', 'final/refine_summary.tsv': '8613db51a08c4ad70d5e0cb07cf4ad91efb8d1d111049bfa72f5b3185c0bf368', 'pool/manifest.json': '75345a98d2e3b06df0b53ff0fa125c43506924d2ffb94959f9c14e547c190d0f'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/SF2_A_D1.tsv.gz'},
    {'sample': 'SF2_A_D2', 'run': 'runs/salterns_rf/SF2_A_D2.rf_merged', 'kind': 'rf_merged', 'pool_mags': 16, 'pool_mags_hq': 8, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '0c8ba83f1d6c03acff986d88d1db347103667aca67bd49243ad06c52afc93a1b', 'final/refine_summary.tsv': '7406660b18d869c20080dd2ececda7ce6e9ba986e3c75143237fe034428dfac0', 'pool/manifest.json': '6821f12b0377feb99f55ab2a85c31c33aac266d7183ec25013c3d713629c110d'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/SF2_A_D2.tsv.gz'},
    {'sample': 'SF2_A_H2O', 'run': 'runs/salterns_rf/SF2_A_H2O.rf_merged', 'kind': 'rf_merged', 'pool_mags': 23, 'pool_mags_hq': 7, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'e4ad1386944d65346355c0c4424cdff066530fc383db975c04b594b0768161ad', 'final/refine_summary.tsv': '602ffec699c609c0a31b1ab79b796b2aef8b530af72c5c41d2f5acb79c629fd3', 'pool/manifest.json': 'a1334f9d6b09503523fdbd7ffd4624dece6ae79dfcd833f272af4120f7dcabc1'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/SF2_A_H2O.tsv.gz'},
    {'sample': 'SF2_B_D1', 'run': 'runs/salterns_rf/SF2_B_D1.rf_merged', 'kind': 'rf_merged', 'pool_mags': 10, 'pool_mags_hq': 5, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'b91e26f5c7ff59ee951f11815e128a4b2c09227a858a45fa3cc0a868e8e8c3ac', 'final/refine_summary.tsv': '0470568daa2dc67b21161e34f064facb479e8a60c5d06eba291a15a7ffd4f91f', 'pool/manifest.json': '30cdb84d6d81cb49426787dc67f4787bedf4ec698ae1012117d3e62c3c8c66ac'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/SF2_B_D1.tsv.gz'},
    {'sample': 'SF2_B_D2', 'run': 'runs/salterns_rf/SF2_B_D2.rf_merged', 'kind': 'rf_merged', 'pool_mags': 17, 'pool_mags_hq': 6, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'b393bd03b8613d4aca4ae819a32fb4fda035916e241d0443b95222a3a30c69d1', 'final/refine_summary.tsv': '06e3b65335aa36a8b60817b3515be17d95896fb68be06eef8f48eaf0ee7bf8ee', 'pool/manifest.json': 'e20f37d02d2c8ec78540da8642c1be31631ff2866aed4786169c4a0b98d4bead'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/SF2_B_D2.tsv.gz'},
    {'sample': 'SF2_B_H2O', 'run': 'runs/salterns_rf/SF2_B_H2O.rf_merged', 'kind': 'rf_merged', 'pool_mags': 27, 'pool_mags_hq': 5, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'ed9da3137d0df1b1f080bf7d44c98adaabfb162d8d5a672868c296345fe821db', 'final/refine_summary.tsv': 'b458f9c3a8edb094d497473ca49cc252fd71bd3e22088b18d1b91859cff92486', 'pool/manifest.json': 'f7ce9cf9c9acf87a014102c4a0ee284bc222ea8a8592cbcd4d5fc073fdb7d028'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/SF2_B_H2O.tsv.gz'},
    {'sample': 'SF2_C_D1', 'run': 'runs/salterns_all/SF2_C_D1.combined_031', 'kind': 'production', 'pool_mags': 8, 'pool_mags_hq': 2, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': 'fccc391458d16c50d3bef12735f429f95fdba5ca1343d4d3f296384e1c92c367', 'final/refine_summary.tsv': '70bdcd152e3f0563f13002f0e3bc9e801f237a7ed476cf84fcd99982806a2669', 'pool/manifest.json': '93a9a4b305755a46f254b06bafbc8917e3c8eb836332d342838c47f2a4711413'}, 'reference': 'analysis/read_tie_2026-12-29/sf2_c_d1_after/SF2_C_D1.tsv.gz'},
    {'sample': 'SF2_C_D2', 'run': 'runs/salterns_rf/SF2_C_D2.rf_merged', 'kind': 'rf_merged', 'pool_mags': 27, 'pool_mags_hq': 13, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '76b0c51512d89fc7b7634df7a9ccd969d469c64cf52ff09c6372c6a32a6da667', 'final/refine_summary.tsv': '4785d97e87f6562c79fe7d430e93492f3bf9e04bfb12e916acea6826fd26f446', 'pool/manifest.json': '4ad8791cec6800224c1f3efd7696561ffbb76f43602bc8d2b0c66355e6032770'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/SF2_C_D2.tsv.gz'},
    {'sample': 'SF2_C_H2O', 'run': 'runs/salterns_rf/SF2_C_H2O.rf_merged', 'kind': 'rf_merged', 'pool_mags': 27, 'pool_mags_hq': 7, 'pooled': 0, 'pooled_hq': 0, 'sha256': {'final/manifest.json': '5abc82e431eecda6924dbe79475b6e18e312abc5110d84b8c1fdd7e41e0ae8a5', 'final/refine_summary.tsv': 'beab6bbfa530e351cec4eaf86cc2b97949668db62c2b462b0514f2b3a1f4fc6a', 'pool/manifest.json': 'c12dc384366621664352ffaac73b7d6d1fea1d23f4b0c035f7737337c23cbaac'}, 'reference': 'analysis/read_tie_2026-12-29/after_manifests/SF2_C_H2O.tsv.gz'},
)
# END TABLE


class AdoptedError(Exception):
    """A sample with no current run, or a current run that no longer matches its row."""


def _rows(rows=None):
    rows = ADOPTED if rows is None else rows
    if not rows:
        raise AdoptedError(f"the cut-over table is empty: run analysis/cutover_2026-12-30/make_table.py ({PLAN})")
    return rows


def samples(rows=None):
    """The samples, in table order."""
    return [r["sample"] for r in _rows(rows)]


def row(sample, rows=None):
    """The table row of one sample; AdoptedError if it has none (there is no fallback to production's runs)."""
    for r in _rows(rows):
        if r["sample"] == sample:
            return r
    raise AdoptedError(f"{sample!r} has no current run in the cut-over table ({PLAN})")


def run_dir(sample, root=PKG, rows=None):
    """The absolute path of the sample's current run folder."""
    return os.path.join(root, row(sample, rows)["run"])


def runs(root=PKG, rows=None):
    """{sample: absolute path of its current run folder}."""
    return {r["sample"]: os.path.join(root, r["run"]) for r in _rows(rows)}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


#: pool/manifest.json entry source -> (count key, HQ count key, summary key, summary HQ key)
_SOURCES = {"mag": ("pool_mags", "pool_mags_hq", "pool_mags", "pool_mags_hq"),
            "cluster_genome": ("pooled", "pooled_hq", "pool_clusters", "pool_clusters_hq")}


def pool_counts(run):
    """Pool counts of one run folder, recounted from the entries of pool/manifest.json: MAGs (source 'mag') and
    pooled cluster genomes (source 'cluster_genome'), each with its HQ count. An entry of another source, or a count
    that disagrees with the manifest's own _meta summary, is an error."""
    man = json.load(open(os.path.join(run, "pool", "manifest.json")))
    summ = (man.get("_meta") or {}).get("summary") or {}
    out = dict.fromkeys(COUNT_KEYS, 0)
    for k, e in man.items():
        if k.startswith("_"):
            continue
        if e.get("source") not in _SOURCES:
            raise AdoptedError(f"{run}: pool entry {k} has source {e.get('source')!r}")
        n, nhq, _, _ = _SOURCES[e["source"]]
        out[n] += 1
        out[nhq] += bool(e.get("hq"))
    for n, nhq, sn, snhq in _SOURCES.values():
        for k, sk in ((n, sn), (nhq, snhq)):
            if sk in summ and summ[sk] != out[k]:
                raise AdoptedError(f"{run}: pool/manifest.json has {out[k]} entries for {k}, its summary {sk} = {summ[sk]}")
    return out


def verify(root=PKG, rows=None, totals=None):
    """Check every row against the files: the folder exists, the pinned files hash as recorded, the pool counts
    equal the row, and the sums equal TOTALS. Returns {"rows", "totals"}; raises AdoptedError listing every problem."""
    rows = _rows(rows)
    totals = TOTALS if totals is None else totals
    problems, sums = [], dict.fromkeys(COUNT_KEYS, 0)
    if len({r["sample"] for r in rows}) != len(rows):
        problems.append("a sample appears twice in the table")
    for r in rows:
        d = os.path.join(root, r["run"])
        if not os.path.isdir(d):
            problems.append(f"{r['sample']}: no folder {d}")
            continue
        for rel in PINNED:
            p = os.path.join(d, rel)
            got = sha256_file(p) if os.path.exists(p) else None
            if got != r["sha256"][rel]:
                problems.append(f"{r['sample']}: {rel} {'is missing' if got is None else 'changed'} "
                                f"(table {r['sha256'][rel][:16]}, now {(got or '-')[:16]})")
        try:
            c = pool_counts(d)
        except (OSError, ValueError, AdoptedError) as exc:
            problems.append(f"{r['sample']}: pool counts: {exc}")
            continue
        for k in COUNT_KEYS:
            if c[k] != r[k]:
                problems.append(f"{r['sample']}: {k} {c[k]} (table {r[k]})")
            sums[k] += c[k] or 0
    for k in COUNT_KEYS:
        if sums[k] != totals[k]:
            problems.append(f"total {k} {sums[k]} (expected {totals[k]})")
    if problems:
        raise AdoptedError(f"{len(problems)} problem(s):\n  " + "\n  ".join(problems))
    return {"rows": len(rows), "totals": sums}


def _cli_list(a):
    for r in _rows():
        print("\t".join([r["sample"], r["kind"], r["run"]] + [str(r[k]) for k in COUNT_KEYS]))


def _cli_verify(a):
    res = verify()
    print(f"cut-over table OK: {res['rows']} runs; " + ", ".join(f"{k} {v}" for k, v in res["totals"].items()))


def add_cli(sub):
    p = sub.add_parser("adopted", help="which salterns run is current (cut-over table): list, verify")
    ps = p.add_subparsers(dest="adopted_cmd", required=True)
    ps.add_parser("list", help="sample, kind, run folder and pool counts").set_defaults(fn=_cli_list)
    ps.add_parser("verify", help="check folders, pinned sha256 values and pool counts").set_defaults(fn=_cli_verify)
