"""Audit final reporting artifacts without changing simulation outputs."""
from pathlib import Path
from html.parser import HTMLParser
import csv
import hashlib
import json

RUN = Path(__file__).resolve().parents[1]

class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.paths = []

    def handle_starttag(self, tag, attrs):
        self.paths.extend(v for k, v in attrs if k in ('href', 'src'))

parser = Links()
parser.feed((RUN / 'report.html').read_text())
missing = [p for p in parser.paths if not (RUN / p).is_file()]
completion = json.loads((RUN / 'checks/completion.json').read_text())
with (RUN / 'checks/numerical_validation.csv').open() as stream:
    checks = list(csv.DictReader(stream))
status = json.loads((RUN / 'runner_status.json').read_text())
errors = [c for c in status['commands'] if c['returncode']]
with (RUN / 'checks/post_save_numeric_replay.csv').open() as stream:
    replays = list(csv.DictReader(stream))
audit = {
    'local_report_links': len(parser.paths),
    'missing_local_links': missing,
    'complete': completion['records'] == 600000 and completion['result_files'] == 1500,
    'all_numerical_checks_passed': all(c['passed'] == 'TRUE' for c in checks),
    'nonzero_process_exits': len(errors),
    'post_save_error_batches_verified': len(replays) == 4 and all(r['all_result_fields_equal'] == 'TRUE' for r in replays),
    'original_study_unchanged': json.loads((RUN / 'checks/original_study_preservation.json').read_text())['passed'],
    'runner_finished': status['finished'],
    'final_source_sha256': {str(p.relative_to(RUN)): hashlib.sha256(p.read_bytes()).hexdigest()
                            for p in sorted((RUN / 'scripts').glob('*')) if p.is_file()},
    'protocol_sha256': hashlib.sha256((RUN / 'protocol.md').read_bytes()).hexdigest(),
}
audit['passed'] = (not missing and audit['complete'] and audit['all_numerical_checks_passed']
                   and len(errors) == 4 and audit['post_save_error_batches_verified']
                   and audit['original_study_unchanged'] and audit['runner_finished'])
(RUN / 'checks/final_audit.json').write_text(json.dumps(audit, indent=2) + '\n')
print({k: v for k, v in audit.items() if 'sha256' not in k})
if not audit['passed']:
    raise SystemExit('Final artifact audit requires review')
