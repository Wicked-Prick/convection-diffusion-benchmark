"""python3 -B -m unittest discover -s paired -p test_forecast.py"""
import csv
from io import StringIO
import unittest

if __package__:
    from . import forecast as f
else:
    import forecast as f


def fixture(task, n):
    # Synthetic counters exercise the selectors only. Nothing is persisted.
    key = f"{task}-{n}"
    return dict(
        task=task, n=n, id=key, model="deepseek-flash", mode="live", http=200,
        protocol="paired-v1", status="valid", scope="full field", order="p=j*N+i",
        centres="((i+0.5)/N,(j+0.5)/N)", t=None if task == "step" else 0.05,
        values=[0]*n**2, ms=123, actual_count=n*n, expected=n*n,
        returned_model="deepseek-flash", finish_reason="stop",
        diagnostic=dict(category="ok", rows=n, lengths=[n]*n,
                        expected=n*n, observed=n*n, numeric=n*n),
        request=dict(model="deepseek-flash", thinking=dict(type="disabled"),
                     max_tokens=f.LIMITS.get(key, 2048),
                     messages=[dict(role="user", content=f"Return ONLY {n} plain text lines")]),
        usage=dict(input=200, output=n*n*2+1, total=n*n*2+201),
    )


class ForecastTest(unittest.TestCase):
    def test_scenarios(self):
        self.assertEqual(f.TILES, ((225, 64, 64), (15, 64, 40), (15, 40, 64), (1, 40, 40)))
        self.assertEqual(sum(q*w*h for q, w, h in f.TILES), 1_000_000)
        buf = StringIO()
        f.main([], buf)
        step, transport = csv.DictReader(StringIO(buf.getvalue()))
        for row in (step, transport):
            self.assertEqual(row["basis"], "assumed")
            self.assertEqual(row["source_server_wall_ms"], "")
            self.assertEqual(row["input_est"], "131072")
            self.assertEqual(row["blocks"], "256")
            self.assertEqual(row["serial_server_wall_formula"],
                             "225*T(64x64) + 15*T(64x40) + 15*T(40x64) + T(40x40)")
        self.assertEqual(step["output_est"], "3000000")
        self.assertEqual(step["usd_peak_est"], "3.63932160")
        self.assertEqual(transport["output_est"], "8000000")
        self.assertEqual(transport["usd_offpeak_est"], "4.81966080")

    def test_largest_valid_per_task(self):
        records = [fixture("step", 64), fixture("transport", 16), fixture("step", 8)]
        step, transport = f.forecast(records)
        self.assertEqual(step["source_id"], "step-64")
        self.assertEqual(step["source_server_wall_ms"], 123)
        self.assertEqual(step["input_est"], (200+32)*256)
        self.assertEqual(step["output_est"], 2_000_000+256)  # round per block
        self.assertEqual(transport["source_id"], "transport-16")
        self.assertEqual(list(f.forecast(records[:1]))[1]["basis"], "assumed")
        with self.assertRaises(ValueError):
            f.select(records + records)

    def test_exclude_noncomparable_records(self):
        base = fixture("step", 8)
        self.assertFalse(f.eligible(fixture("transport", 8)))
        for patch in (
            dict(scope="points only"), dict(protocol="pilot"), dict(mode="mock"),
            dict(actual_count=63), dict(finish_reason="length"),
            dict(status="invalid"), dict(ms=0), dict(ms=float("nan")), dict(http=429),
            dict(values=[0]*63), dict(values=[float("inf")]*64), dict(values=[True]*64),
            dict(usage=None), dict(usage=dict(input=10, output=10, total=21)),
            dict(diagnostic={**base["diagnostic"], "numeric": 63}),
            dict(diagnostic={**base["diagnostic"], "lengths": [7, 9]+[8]*6}),
            dict(request={**base["request"], "tools": []}),
        ):
            self.assertFalse(f.eligible({**base, **patch}), patch)


if __name__ == "__main__":
    unittest.main()
