# 用本地 Qwen 和 Pi 跑 PMx 题库

这个文件给负责启动测试的 agent 阅读。受测的 Pi 每题开一个新会话，只看该题的公开材料。协调 agent 负责准备环境、启动、保存进度和汇总结果，不参与解题。

## 直接复制给协调 agent 的指令

> 阅读仓库根目录的 RUN_LOCAL_QWEN.md 并按它执行。在我已准备好的独立测试环境中，使用当前本地 Qwen 和 Pi，申请 low 推理强度。先跑 three 三题检查交付，再用全新目录跑 balanced30。允许 Pi 执行分析代码并自动重放评分。请在开始前和结束时打印绝对路径，保留原始失败和日志，报告每个难度、领域的分配数、提交数、重放数、平均分和关键判断错误。只用本机模型，不上传结果，不改答案，不替受测模型补交。

把 balanced30 换成 full 就会在检查通过后跑 200 题。已有一次成功检查时可以直接指定目标样本。若用户只指定一个样本，只跑指定样本。如果没有授权重放，去掉 `--execute-script` 并停在提交阶段。

## 1. 先确认环境

- 在独立测试账户或虚拟机中运行。Pi 会自动调用 bash、读写文件，评分也会执行生成的代码。工作目录、离线模式和禁用插件都不能隔离主机。不要放入私人数据、云密钥或其他项目。正式盲测还需在系统层面限制网络及对评分器、参考答案和其他会话的访问。
- 从仓库根目录运行。需要 Python 3.10+、Node.js 22.19+，以及已加载目标模型并支持工具调用的本地服务。默认使用 Ollama 的 `http://127.0.0.1:11434/v1`。不自动下载权重或切换到云端。没有本地服务时，报告连接错误和所需端口。
- 记录当前提交和 Pi 版本。已有可用的专用环境时跳过安装。在新环境中使用下面的命令。安装依赖需要联网，模型推理只发往本机。

```bash
git rev-parse HEAD
python3 -m venv .venv
.venv/bin/python -m pip install -e .
if ! command -v pi >/dev/null 2>&1; then
  npm install --prefix "$HOME/.local/pmx-pi" --ignore-scripts @earendil-works/pi-coding-agent@1.8.0
  export PATH="$HOME/.local/pmx-pi/node_modules/.bin:$PATH"
fi
pi --version
```

先检查环境变量 PMX_PI_BASE_URL、PMX_PI_MODEL、PMX_PI_REVISION 是否来自旧实验。仅保留本次用户指定的值。用下列命令查看服务返回的模型 ID。

```bash
curl --noproxy '*' -fsS "${PMX_PI_BASE_URL:-http://127.0.0.1:11434/v1}/models"
```

只有一个名称含 Qwen 的模型时可以自动选择。有多个时，用 `export PMX_PI_MODEL='精确的模型ID'`，不得猜测。模型系列、参数量、4 bit 量化和推理强度是不同属性。用户要求特定版本或量化时须核对实际权重，不能只凭名称认定。Ollama 会尝试读取模型摘要、量化格式和服务版本。其他服务如 LM Studio 可设置 `export PMX_PI_BASE_URL=http://127.0.0.1:1234/v1`，并用 `export PMX_PI_REVISION='实际权重版本、量化、服务版本'` 记录真实信息。没有服务端摘要时，手填信息无法验证同名权重是否改变。自定义服务须兼容 OpenAI Chat Completions，无需真实密钥。

## 2. 运行指定样本

新开一个终端时先恢复上面的 PATH 和必要的环境变量。每次新实验使用不同的 OUT，保留终端打印的路径。下面是三题检查的完整命令。

```bash
SAMPLE=three
OUT="$HOME/pmx-runs/qwen-$SAMPLE-$(date +%Y%m%d-%H%M%S)"
echo "$OUT"
.venv/bin/python -m harness.local_pi run --sample "$SAMPLE" --thinking low --timeout 900 --out "$OUT" --execute-script
```

每题最多 900 秒，顺序运行以降低本机内存压力。若用户要求先检查再长跑，先确认三个会话的模型、工具和重放记录。出现基础设施故障、完全没有交付或没有成功重放时，保留原目录，先报告问题。普通低分和科学错误需要保留，不能因此重跑。检查通过后，对用户指定的样本重新执行上面的代码块，只修改第一行，例如 `SAMPLE=balanced30`。不要等用户逐题确认。

| SAMPLE | 题数 | 用途 |
| --- | ---: | --- |
| three | 3 | 007 NCA、119 DDI、052 PopPK，各一个难度，供检查流程 |
| balanced30 | 30 | 开发集每档 10 题，每档八个领域，困难档含 PopPK、PBPK、QSP，与 three 无重叠 |
| random10 | 10 | 全库按种子抽样，默认 42，试其他样本可加 `--seed 2027` |
| stratified80 | 80 | 基础 8、标准 24、进阶 32、挑战 16，后两类合为困难档 |
| full | 200 | 简单 40、中等 64、困难 96 |

也可将 `--sample "$SAMPLE"` 替换为 `--selection /绝对路径/selection.json`，指定 rubric 3 题单。随机、80 题和全库可能包含留出题，勿据此调优后再称为独立验证。正式对照要在任何作答前锁定各套配置和相同题单。可用 `--prepare-only` 代替 `--execute-script` 先导出，再从 OUT/run 取得清单用于预登记。balanced30 是探索样本，未完成正式三套配置的 90 次测试。

## 3. 查进度、中断和恢复

长跑可加 `--max-new-tasks 5` 分批。暂停时保留 OUT，模型和题单都锁定在该目录。不要再用 run 覆盖旧目录。若换了终端，用 `ls -dt "$HOME"/pmx-runs/*` 找回路径，并重新设置 OUT。

```bash
.venv/bin/python -m harness.local_pi status --out "$OUT"
.venv/bin/python -m harness.local_pi resume --out "$OUT" --execute-script
```

status 可离线查看。resume 只启动尚未尝试的题。服务断线后，先恢复原模型再继续。已记录的超时、中断、错误或未交卷仍计入分配数。设置、模型或题库有变化时另开新实验。若预检失败，查看 `run/pi_logs/preflight-*/logs/`。若本地后端不支持推理设置，可另开一轮使用 `--thinking off`，单独报告。Pi 请求的 low 和后端实际执行的强度需分开记录，空白代表未知。

全部尝试完成后，若之前跳过评分，审查脚本并取得执行授权后可离线运行

```bash
.venv/bin/python -m harness.local_pi grade --out "$OUT" --execute-script
```

## 4. 汇报和交接

- 先报告 OUT 绝对路径、样本、模型、量化来源、Pi 版本、推理设置、每题时限和是否完成。未完成只报进度。
- `$OUT/by_band.json` 按总体、难度、领域及交叉分组。mean_all 包含未交卷，mean_completed 只看成功重放。两者同时报告。题源等级 A/B/C 与计算难度分别统计。
- `$OUT/run/results.csv` 有逐题分数、状态、重放、硬门槛、推理强度和 token 使用记录。领域编号见 [README](README.md#what-the-benchmark-tests)。`$OUT/run/eval_summary.json` 中优先检查 primary_signals.mismatches_at_least_95，防止高分掩盖关键决策错误。
- `$OUT/run/题目ID/` 保留脚本、solution.json、script_metrics.json 和评分诊断。`$OUT/run/pi_logs/题目ID/` 保留工具日志和 attempt.json。不要把日志或配置自动上传。
- 比较时保留 `selection.json` 和 `run/run_manifest.json`。分享前删除绝对路径等私人信息。三十题平均分不能外推到两百题，一个本地组合也不能填满三档能力表。
