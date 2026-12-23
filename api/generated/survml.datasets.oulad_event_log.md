> OULAD as an event log: assessment results and withdrawal with days since the module start.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.oulad_event_log.html

# survml.datasets.oulad_event_log

survml.datasets.oulad_event_log(*module='BBB'*, *presentation=None*, *pass_mark=40.0*, *home=None*, *data=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/datasets.html#oulad_event_log)

OULAD as an event log: assessment results and withdrawal with days since the module start.

Events: `pass:<type>` / `fail:<type>` per submitted assessment (first occurrence per type is what sequence mining sees), `late` for a submission after the deadline, `withdrawal`. Returns `(log,end,students)`.
