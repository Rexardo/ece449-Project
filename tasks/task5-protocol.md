# Task 5 对照协议与复跑说明

## 正式流程

运行前用项目的 .venv/bin/python scripts/task5.py freeze 核对 Task 2–4 的正式记录，冻结四份配置、三份计数文件及去标签清单、CLI 源码、Python 环境、产物清单和容差。脚本为人工、agent 首跑和 agent 重跑分别准备独立目录，每个目录只有去标签输入、工具快照和协议。各阶段的 CLI 从该次运行自己的上一阶段读取。参考标签由保管人留到 Task 6。

人工使用同样的逐步命令。agent 从新的会话读取两个 skill，自行决定检查及交接。执行脚本逐条记录现有 prepare build、analyze annotate 和 analyze integrate 的命令、退出状态、日志及产物哈希。

| 阶段 | 预期检查 |
| --- | --- |
| build | 三个供体分别保留 1,929、1,712、3,588 个细胞，保留 20,125 个基因 |
| annotate | 7,229 个唯一预测键，涵盖三个供体，产物包含类别定义 |
| integrate | 7,229 行对齐，PCA 和 Harmony 为 30 维，两套 UMAP 为 2 维 |
| finish | 核对三个清单、交接键和嵌入，写入该次正式 run_manifest.json |

## 计数口径

准备输入、安装依赖、创建会话、发出初始任务、人工按协议执行常规命令，均记录为运行前准备或正常执行。运行开始后，为恢复流程需要人补文件、临时批准、改变配置、手工修复或接管，每次独立事件记一次人工介入。工具自行恢复不计作人工介入，故障及恢复仍登记。用 scripts/task5.py intervention 阶段 描述 登记；用 decision 记录有证据的判断。未开始或未验收的运行在对照表中保留缺失值。

比较 QC 逐细胞表、预测离散字段、行列轴和原始计数的精确一致性。预测浮点分数及 X 的绝对与相对容差均为 1e-6。四套嵌入的绝对容差为 1e-5，相对容差为 1e-6。报告实际最大绝对差值，同时保留各自的输出哈希。这个对照使用同一套 CLI，衡量流程执行过程和复现性。

## 执行与交接

在对应工作目录按顺序运行脚本的 step build、step annotate、step integrate、finish，每条使用项目 .venv/bin/python。终端成功后保留 logs/ 和 run_manifest.json。若步骤失败，保留日志并记录后续处理。回到原仓库，运行 .venv/bin/python scripts/task5.py compare 刷新 runs/task5-comparison/ 的对照表。Task 6 接收已验收运行的 manifest、QC 保留键、逐细胞预测与类别定义、30 维整合前后嵌入和配置，及运行对照，按正式协议进行盲评。

## 干净会话提示

在新的 Codex 会话打开指定的 Task 5 工作目录。读取本协议及两个 skills 下的 SKILL.md，仅用当前工作目录内的冻结快照和去标签输入。使用明确提供的项目虚拟环境 Python，按两份 skill 调用 scripts/task5.py step build、step annotate、step integrate，再运行 finish。使用 decision 记录至少一项根据日志或产物做出的判断及其影响。若需运行中人工协助，登记 intervention 和对应证据。回传 run_id、run_manifest.json 路径、三个阶段状态、诊断及运行中介入次数。
