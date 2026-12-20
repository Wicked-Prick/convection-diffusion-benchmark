-- The legacy nine full-field runs never share IDs with the new point samples.
CREATE TABLE sample_runs (
  mode text NOT NULL CHECK (mode IN ('mock','live')),
  sample_id text NOT NULL CHECK (sample_id IN ('step-xx-n10','step-xx-n1000','transport-t005-n1000')),
  PRIMARY KEY (mode,sample_id),
  created timestamptz NOT NULL DEFAULT now(),
  status text NOT NULL CHECK (status IN ('pending','valid','invalid','http','network','timeout')),
  request jsonb NOT NULL,
  response jsonb,
  model text,
  http integer,
  ms integer,
  result jsonb,
  metrics jsonb,
  method_check text,
  CHECK (status <> 'valid' OR (result IS NOT NULL AND (mode <> 'live' OR (metrics IS NOT NULL AND response IS NOT NULL))))
);
