-- Transport 8x8 belongs to the original archived study and has no new slot.
CREATE TABLE paired_v1_runs (
  mode text NOT NULL CHECK (mode IN ('mock', 'live')),
  id text NOT NULL CHECK (id IN (
    'step-8', 'step-16', 'step-64', 'transport-16', 'transport-64'
  )),
  PRIMARY KEY (mode, id),
  created timestamptz NOT NULL DEFAULT now(),
  status text NOT NULL DEFAULT 'pending' CHECK (status IN (
    'pending', 'valid', 'invalid', 'http', 'network', 'timeout'
  )),
  audit jsonb,
  CHECK ((status = 'pending') = (audit IS NULL)),
  CHECK (audit IS NULL OR (
    jsonb_typeof(audit) = 'object' AND
    audit @> jsonb_build_object('id', id, 'mode', mode, 'status', status)
  ))
);

-- A process interruption leaves a durable lock until the owner reconciles it.
CREATE UNIQUE INDEX paired_v1_one_live_job ON paired_v1_runs(mode)
  WHERE mode = 'live' AND status = 'pending';
