#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../web"
[[ ${CODESPACES:-} == true && ${CODESPACE_NAME:-} =~ ^[a-z0-9-]+$ &&
   ${GITHUB_CODESPACES_PORT_FORWARDING_DOMAIN:-} == app.github.dev ]] ||
  { echo 'Expected a GitHub Codespace on app.github.dev' >&2; exit 1; }
export HYDRO_ORIGIN="https://${CODESPACE_NAME}-3000.app.github.dev"
export DEEPSEEK_MODE=mock
extra=()
case "${1:-mock}" in
  paired-mock|paired-live) extra=(-f compose.paired.yaml) ;;
  hotspot-mock|hotspot-live) extra=(-f compose.hotspot.yaml) ;;
  samples-mock|samples-live) extra=(-f compose.samples.yaml) ;;
esac
case "${1:-mock}" in
  mock|samples-mock|hotspot-mock|paired-mock) unset DEEPSEEK_API_KEY ;;
  live|samples-live|hotspot-live|paired-live)
    : "${DEEPSEEK_API_KEY:?Set the user Codespaces secret first}"
    [[ -n ${DEEPSEEK_API_KEY//[[:space:]]/} ]] || exit 1
    gh codespace ports visibility 3000:private -c "$CODESPACE_NAME" ||
      { echo 'Cannot enforce private forwarding. Live startup blocked.' >&2; exit 1; }
    export DEEPSEEK_MODE=live ;;
  *) exit 2 ;;
esac
for i in {1..30}; do docker info >/dev/null 2>&1 && break; sleep 1; done
docker compose --env-file /dev/null -p hydro-codespaces -f compose.yaml -f compose.codespaces.yaml "${extra[@]}" up --build -d --wait
echo "Hydro (${1:-mock}) — $HYDRO_ORIGIN"
