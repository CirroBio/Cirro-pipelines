
# Cirro-pipelines

Pipeline configurations for Cirro


## Files

| File name               | Description                                                                                                    | Documentation |
| ----------------------- | -------------------------------------------------------------------------------------------------------------- | ------------- |
| process-definition.json | Database entry for registering the process                                                                     | [schemas/process-definition.schema.json](./schemas/process-definition.schema.json) |
| process-form.json       | Renders the run analysis form                                                                                  | [Customizing the Form](https://cirro.bio/docs/build/pipelines/configuration/#form-reference) |
| process-input.json      | Maps the workflow parameters to the parameters from Cirro                                                      | [Form-To-Workflow Mapping](https://cirro.bio/docs/build/pipelines/configuration/#form-to-workflow-input-mapping) |
| process-output.json     | Post process tasks, these are typically steps needed to create the web-optimized assets used in visualizations | [Output Files](https://cirro.bio/docs/build/pipelines/configuration/) |
| process-compute.config  | Nextflow/Cromwell compute environment overrides                                                                | [Workflow Configuration override](https://cirro.bio/docs/build/pipelines/configuration/#pipeline-configuration-override) |
| preprocess.py           | Python script to preprocess the input data before running the workflow                                         | [Preprocess](https://cirro.bio/docs/build/pipelines/preprocess-scripts/) |
| README.md               | Documentation for the pipeline, displayed in the side panel of the pipeline run form                           | [Providing Documentation](https://cirro.bio/docs/build/pipelines/configuration/#providing-documentation) |
