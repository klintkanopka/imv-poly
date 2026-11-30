#!/bin/bash
# notify.sh -- post a message to Slack through the lab's notify-slack, called by
# its full path, $KANOPKALAB/bin/notify-slack, with KANOPKALAB from
# hpc/config.sh (batch shells may not have the lab profile, so neither PATH nor
# $HOME is used). The webhook is in the lab folder's etc/, never in this
# repository. NOTIFY_SLACK overrides the script (for testing).
#   bash hpc/notify.sh "message"
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
MSG=${1:-"(no message)"}
SCRIPT="${NOTIFY_SLACK:-$KANOPKALAB/bin/notify-slack}"
if [ -x "$SCRIPT" ]; then
  "$SCRIPT" "$MSG" </dev/null || echo "notify.sh: Slack post failed (notify-slack exit $?)"
else
  echo "notify.sh: $SCRIPT not found or not executable; message was: $MSG"
fi
