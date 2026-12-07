Launcher of the final run, read back from ada-25:/userdata/schmittj/g27/wait_then_final3.sh on 2026-11-26
(sha256 fe0a1b3e57875dddf715cf5ab8584e3cb7a0b247d8c8e5cdd0e3079555cf0f5b, mtime 2026-11-25 16:05):

#!/bin/bash
cd /userdata/schmittj/g27
while pgrep -u schmittj -f "code_final2/jobs/final_run.sh" > /dev/null; do sleep 30; done
sleep 20
exec code_final3/jobs/final_run.sh /userdata/schmittj/g27/code_final3 /userdata/schmittj/g27/final3 > final3_driver.log 2>&1

Both arguments are absolute paths (this settles finding 1 of reviews/gpt62/round3_REPORT.md for this run).
