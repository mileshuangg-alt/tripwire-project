#!/bin/bash
# cpLogD v2.0 offline inference on the frozen PPB development structures (Tripwire-CYP-016 feasibility pass).
# Reuses the launch verified by smoke2.sbatch (job 3612330): SIF through its runscript, loopback-only Jetty via a
# read-only bind of a one-line http.ini, process-group stop. Input is dev_input.tsv (ik <TAB> SMILES; no labels).
# Submit with the input hash from the local manifest:
#   sbatch --export=ALL,INPUT_SHA256=<sha256 of dev_input.tsv> cplogd_infer.sbatch
# Every structure gets one POST (confidence 0.8; the midpoint does not depend on it). Failures are kept, never dropped.
#SBATCH --job-name=cplogd-infer
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:40:00
#SBATCH --output=/mnt/fac/CX900004_DS117/tripwire-project/cplogd_v2/dev_inference/infer_%j.out
#SBATCH --error=/mnt/fac/CX900004_DS117/tripwire-project/cplogd_v2/dev_inference/infer_%j.err
set -u
ROOT=/mnt/fac/CX900004_DS117/tripwire-project/cplogd_v2
SIF_NAME=cplogd_v2_amd64_281338b9.sif
INPUT=$ROOT/dev_inference/dev_input.tsv
OUT=$ROOT/dev_inference/run_${SLURM_JOB_ID}
STAGE=/tmp/mhuang8-cplogd-${SLURM_JOB_ID}
mkdir -p "$OUT" "$STAGE" /tmp/jetty
PID=""; PGID=""
MYPG=$(ps -o pgid= -p $$ | tr -d ' ')
stop_server() {
  if [ -n "$PGID" ] && [ "$PGID" != "$MYPG" ]; then
    kill -TERM -- "-$PGID" 2>/dev/null; sleep 3; kill -KILL -- "-$PGID" 2>/dev/null
  elif [ -n "$PID" ] && kill -0 "$PID" 2>/dev/null; then
    kill "$PID"; sleep 3; kill -9 "$PID" 2>/dev/null
  fi
}
cleanup() { stop_server; rm -rf "$STAGE"; }
trap cleanup EXIT
fail() { echo "INFER FAIL: $1"; exit 1; }
listen_addrs() { awk 'NR>1 && $4=="0A" && $2 ~ /:1F90$/ {print $2}' /proc/net/tcp /proc/net/tcp6 2>/dev/null; }

echo "host=$(hostname) job=$SLURM_JOB_ID date=$(date -Is)"
command -v curl >/dev/null || fail "curl not available on this node"
command -v apptainer >/dev/null || fail "apptainer not available on this node"
command -v setsid >/dev/null || fail "setsid not available on this node"
[ -n "${INPUT_SHA256:-}" ] || fail "INPUT_SHA256 was not passed with --export"
GOT_IN=$(sha256sum "$INPUT" | awk '{print $1}')
echo "INPUT_SHA256 expected=$INPUT_SHA256 got=$GOT_IN"
[ "$GOT_IN" = "$INPUT_SHA256" ] || fail "dev_input.tsv hash differs from the local manifest"
N_IN=$(wc -l < "$INPUT" | tr -d ' ')
echo "INPUT_LINES: $N_IN"

if timeout 8 curl -sS -o /dev/null https://ghcr.io 2>"$OUT/offline_probe.err"; then echo "OFFLINE_PROBE: reachable (node is NOT offline)"; else echo "OFFLINE_PROBE: unreachable (node is offline)"; fi

cp "$ROOT/images/$SIF_NAME" "$STAGE/" && cp "$ROOT/smoke/http_loopback.ini" "$STAGE/"
EXPECT=$(awk '{print $1}' "$ROOT/provenance/${SIF_NAME}.sha256")
GOT=$(sha256sum "$STAGE/$SIF_NAME" | awk '{print $1}')
echo "SIF_SHA256 expected=$EXPECT staged=$GOT"
[ "$EXPECT" = "$GOT" ] || fail "staged SIF hash differs from the recorded hash"
echo "INI_SHA256 $(sha256sum "$STAGE/http_loopback.ini" | awk '{print $1}')"

INI_BIND="$STAGE/http_loopback.ini:/var/lib/jetty/start.d/http.ini:ro"
apptainer exec --bind "$INI_BIND" "$STAGE/$SIF_NAME" sh -c 'java -jar $JETTY_HOME/start.jar jetty.base=$JETTY_BASE jetty.home=$JETTY_HOME --list-config' > "$OUT/list_config.txt" 2>&1
grep -F 'jetty.http.host' "$OUT/list_config.txt" | tee "$OUT/list_config_host_line.txt"
grep -F 'jetty.http.host' "$OUT/list_config.txt" | grep -qF '127.0.0.1' || fail "effective jetty.http.host is not 127.0.0.1; server NOT started"

cd "$OUT"
setsid apptainer run --pwd /home/jetty2/app --bind "$INI_BIND" "$STAGE/$SIF_NAME" > "$OUT/server.log" 2>&1 &
PID=$!
PGID=$(ps -o pgid= -p "$PID" 2>/dev/null | tr -d ' ')
echo "SERVER_PID=$PID SERVER_PGID=$PGID SCRIPT_PGID=$MYPG"
A=""
for i in $(seq 1 240); do
  A=$(listen_addrs)
  [ -n "$A" ] && break
  kill -0 "$PID" 2>/dev/null || fail "server process exited before listening (see server.log)"
  sleep 0.5
done
[ -n "$A" ] || fail "server did not listen on 8080 within 120 s"
echo "LISTEN_ADDRS: $A" | tee "$OUT/listen_addrs.txt"
for a in $A; do
  case "$a" in
    0100007F:1F90|00000000000000000000000001000000:1F90|0000000000000000FFFF00000100007F:1F90) ;;
    *) fail "NOT loopback-only ($a); server stopped, no request sent" ;;
  esac
done
HC=000
for i in $(seq 1 120); do
  HC=$(curl -s -o "$OUT/health.json" -w '%{http_code}' http://127.0.0.1:8080/api/v2/health)
  [ "$HC" = "200" ] && break
  sleep 1
done
echo "HEALTH_HTTP: $HC"
[ "$HC" = "200" ] || fail "health did not reach 200"

T0=$(date +%s)
while IFS=$'\t' read -r ik smi; do
  [ -n "$ik" ] || continue
  resp=$(printf '%s' "$smi" | curl -s --max-time 60 -w '\n%{http_code}' -X POST -H 'Content-Type: text/plain' --data-binary @- "http://127.0.0.1:8080/api/v2/predict?confidence=0.8")
  code=${resp##*$'\n'}
  json=${resp%$'\n'*}
  json=$(printf '%s' "$json" | tr -d '\r\n\t')
  printf '%s\t%s\t%s\n' "$ik" "$code" "$json" >> "$OUT/predictions.tsv"
done < "$INPUT"
echo "REQUESTS_ELAPSED_SECONDS: $(( $(date +%s) - T0 ))"
N_OUT=$(wc -l < "$OUT/predictions.tsv" | tr -d ' ')
echo "PREDICTION_LINES: $N_OUT of $N_IN"
echo "HTTP_CODE_COUNTS:"; cut -f2 "$OUT/predictions.tsv" | sort | uniq -c

stop_server; PID=""; PGID=""
sleep 2
if [ -z "$(listen_addrs)" ]; then echo "SERVER_STOPPED: port 8080 no longer listening"; else echo "SERVER_STOP_FAILED: still listening"; fi
echo "STRAY_JAVA_PROCESSES_OF_THIS_USER_ON_NODE: $(pgrep -u "$USER" -f 'start.jar' | wc -l)"
(cd "$OUT" && sha256sum * > SHA256SUMS && cat SHA256SUMS)
echo "INFER_VERDICT: $([ "$N_OUT" = "$N_IN" ] && echo COMPLETE || echo INCOMPLETE)"
echo "INFER DONE"
