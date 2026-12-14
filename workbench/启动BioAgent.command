#!/bin/zsh
cd "$(dirname "$0")" || exit 1
if /usr/bin/curl --silent --max-time 2 http://127.0.0.1:8765/ | /usr/bin/grep -q 'BioAgent 工作台'; then
  open http://127.0.0.1:8765/
else
  exec python3 -B -m bioagent.web --open
fi
