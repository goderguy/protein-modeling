#!/usr/bin/env bash
set -euo pipefail

if [[ -z "${OPENAI_API_KEY:-}" ]]; then
  echo "[ERROR] OPENAI_API_KEY is not set in this shell." >&2
  echo "Export your key, then re-run:  export OPENAI_API_KEY=sk-..." >&2
  exit 2
fi

status=$(curl -sS -o /dev/null -w "%{http_code}" \
  https://api.openai.com/v1/models \
  -H "Authorization: Bearer $OPENAI_API_KEY")

case "$status" in
  200)
    echo "[OK] OpenAI API reachable and key is valid (HTTP 200)." ;;
  401)
    echo "[FAIL] Unauthorized (HTTP 401). The API key is invalid or lacks access." ;;
  403)
    echo "[FAIL] Forbidden (HTTP 403). Check org/project access or firewall." ;;
  429)
    echo "[WARN] Rate limited (HTTP 429). Try again later." ;;
  *)
    echo "[WARN] Unexpected status: $status. Inspect network or account." ;;
esac

