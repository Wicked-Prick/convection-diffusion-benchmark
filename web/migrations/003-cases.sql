-- Every pre-migration record belongs to the time-dependent benchmark.
ALTER TABLE experiments
  ADD COLUMN case_id text NOT NULL DEFAULT 'convection_diffusion',
  ALTER COLUMN t DROP NOT NULL,
  ALTER COLUMN dt DROP NOT NULL,
  ADD CONSTRAINT experiments_case_parameters CHECK (
    (case_id = 'convection_diffusion' AND t IS NOT NULL AND dt IS NOT NULL)
    OR (case_id = 'pure_convection_step' AND n IN (10,20,50,100) AND t IS NULL AND dt IS NULL)
  ),
  ADD CONSTRAINT experiments_id_case UNIQUE (id,case_id);
CREATE INDEX experiments_by_case ON experiments(case_id,id DESC);

-- Preserve the original nine slots per mode. Step previews cannot own runs.
ALTER TABLE runs
  ADD COLUMN case_id text NOT NULL DEFAULT 'convection_diffusion'
    CHECK (case_id = 'convection_diffusion'),
  ADD CONSTRAINT runs_experiment_case FOREIGN KEY (experiment,case_id)
    REFERENCES experiments(id,case_id);
