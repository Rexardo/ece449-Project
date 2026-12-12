# Task 5 缺少预测文件异常对照

实验分支从 f02da56 建立。已验收的正式 Task 5 运行提供整合前检查点和无故障验证参照。固定脚本组执行原 scripts/task5.py step integrate。独立 Codex 会话只收到当前盲态工作区、整合目标、工具权限和冻结设置。

每次实验先校验并复制正式去标签输入、阶段产物和冻结设置，再在两个实验副本中移除同一份 predictions.tsv。无故障参照留在独立的 reference 目录。实验不进入参考标签目录。运行前后记录 main 的 Git 状态和正式 Task 5 运行及交接文件的 SHA-256。

## 复跑

在实验 worktree 根目录运行，使用尚未占用的运行 ID。下面的命令从同级的 `main/` 工作区读取正式 Task 5 产物和 Python 环境。

```sh
project="$(cd ../main && pwd)"
PYTHONDONTWRITEBYTECODE=1 "$project/.venv/bin/python" \
  experiments/task5_missing_predictions.py --baseline "$project" \
  --run-id missing-predictions-local-replay
```

输出在 runs/ 对应实验目录。comparison.tsv 记录从启动到进程退出的墙钟时间，Agent 行包含会话启动、推理、CLI 调用和会话内验收。人工介入采用 Task 5 的运行中口径。会话启动前的授权与准备、释放进程后的独立验证单独看待。

本次正式对照为 missing-predictions-v2。v1 为准备阶段排错，缺少原脚本预检所需的四份去标签文件，实验结果以补齐后两组等价的 v2 为准。
