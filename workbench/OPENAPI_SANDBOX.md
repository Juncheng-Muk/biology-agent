# BioAgent 个人开发者沙盒

在 BioAgent 目录中运行命令。客户端支持 Python 3.9+。运行差异表达工具需[额外的统计环境](RNA_SEQ_DE.md)。个人沙盒使用[百度标准化 OpenAPI](https://aca.bce.baidu.com/doc/Dumate/s/ymu8cfo0x)，与原有 --live 企业版接口独立。

## 现在试跑

```sh
python3 -m bioagent --sandbox-mock --ask '请统计 GSE18508 的样本分组和各样本检测到的基因数。'
python3 -m bioagent --sandbox-mock --ask '比较 FBgn0000008 在两组的表达。'
```

省略 --ask 可在同一进程连续提问。--sandbox-mock 使用本机协议模拟器和规则生成的回复。公开计数矩阵由分析工具逐次校验和读取。7 个样本中处理组有 3 个，对照组有 4 个。14,599 个基因中有 12,359 个至少出现一次非零计数。单基因比较是描述性统计。

## 实现了哪些协议

1. 向标准接口 /openapi-sandbox 的 DescribeToken 发送沙盒 Key 和渠道用户 ID，获取用户 Token。凭证只保存在进程内，后续命令可以用同一渠道用户重新获取。距过期不足十分钟时预刷新；遇到明确的 401 鉴权失败，刷新后最多重试原请求一次。
2. 在服务方分配的 /dispatch/{route}/session 创建会话。Dispatch 用用户 Token 和设备 ID；仅标准接口使用沙盒 Key。设备 ID 随机生成，保存在对应模式的状态目录。
3. 用户问题通过 prompt_async 提交。第一轮要求返回分析计划。程序校验工具名、数据集和参数，执行已登记的 bulk RNA、单细胞表达或染色质峰分析工具，工具表见 [多组学说明](ASSAY_SKILLS.md)。计划不合法时记录拒绝，不执行计算。云端会话设置为禁止其内置工具。
4. 在同一会话发送第二条普通文本消息，包含本地工具的 JSON 结果摘要。公开矩阵和样本表保留在本机。云端可见用户问题和摘要（含经选择的样本统计或单基因计数）。该方式没有使用企业版自定义工具回调。个人版原生工具回填能力仍待服务方确认。
5. 两轮都使用官方文档 1.6 的轮询方案，通过 DescribeSessionStatus 和 DescribeSessionMessages 取得回复。只有匹配当前会话和当前消息 ID 的完整助手文本才作为输出。不订阅 SSE，不需要公网回调服务。阶段 0 不处理云端文件、权限弹窗或训练任务。

## 申请通过后配置

从百度取得沙盒 API Key、分配的 Dispatch 沙盒域名和路由段，并确认此渠道对应的 userId。请以服务方交付的路由为准。下面三项都是占位值。

```sh
export DUMATE_SANDBOX_HOST='替换为沙盒域名'
export DUMATE_SANDBOX_ROUTE='替换为路由段'
export DUMATE_SANDBOX_USER_ID='替换为渠道用户ID'
python3 -m bioagent --sandbox --ask '请检查 GSE18508 的样本分组。'
```

终端会提示隐藏输入沙盒 Key。也可通过本机密钥管理工具注入 DUMATE_SANDBOX_KEY。不要把 Key 放入命令、日志或项目文件。程序既不会采纳企业版 DUMATE_API_KEY，也没有切换到生产环境的回退逻辑。只填写百度发放的沙盒域名。HTTPS 请求不跟随重定向。

真实验收时核对三件事：渠道凭证被接受、两条异步消息均可在同一会话查到、云端回答中的样本数与本地结果文件一致。真实模型是否稳定遵循计划格式、沙盒租户是否接受会话权限参数、以及名额和额度，均需实际开通后验证。

## 状态与恢复

本地模拟和真沙盒分别写入 .bioagent/sandbox-mock 和 .bioagent/sandbox，--state 可指定其他目录。jobs 中保存计算结果与样本表；msg_*.json 保存每次请求的计划及最终回答。仅在自己的设备上保存这些文件。

若提交后断线，用相同模式、相同 --state 目录及渠道用户重新查询，例如 `python3 -m bioagent --sandbox --resume`。程序保留消息 ID，没有证据表明先前消息失败时不会重复提交。若失败发生在消息送达之前（或收到永久错误），恢复可能一直等不到该消息；这时保留原目录排查，使用新的 --state 独立重试。明确的过期鉴权可自动刷新；不透明的网络失败不会自动重发计算请求。

## 复现验证

```sh
python3 -m unittest discover -s tests -v
python3 -B tests/loopback_sandbox.py
```

第二条命令使用假凭证，在 127.0.0.1 临时端口实际发送 HTTP 请求。两条命令都不连接百度。一次本地测试记录见 沙盒实测摘要。

本机规划器已接入单细胞表达和染色质峰集工具。[多组学提问、输入要求与本地验收记录](ASSAY_SKILLS.md)
