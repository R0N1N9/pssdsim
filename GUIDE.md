# pssdsim in plain English

*For anyone: patients, families, clinicians who are new to this. No science background needed. Researchers who want the equations, parameters and how to reproduce them should read [RESEARCHERS.md](RESEARCHERS.md).*

> **This is not medical advice, and it is not evidence that any treatment works.** It is a computer model of ideas. Please talk to a doctor about your own care.

## What is this?

A computer simulation of one big question about PSSD and similar conditions: **why would symptoms last after the medicine has left the body?**

The companion project [PSSD Atlas](https://github.com/R0N1N9/pssdatlas) collects six main ideas from research about what might be going wrong: calming brain steroids, small nerves in the skin, the brain's reward system, blood flow and tissue in the penis, gut and brain inflammation, and the body's sleep and stress settings. This simulator turns those ideas into equations, so that we can ask "if these ideas were true, how would the system behave?"

## The "stuck switch" idea

Picture a marble in a valley. The valley is health. A medicine pushes the marble up a hill. Normally, when the medicine stops, the marble rolls back down into the healthy valley.

The idea being tested here is that several body systems can **hold each other in a bad state**: inflammation lowers calming brain steroids, which worsens sleep and stress, which feeds inflammation, and so on. If that loop is strong enough, there may be a **second valley**, a stuck one, and the marble can stay there after the medicine is gone.

In the simulation:
- **Some virtual patients get stuck and some don't**, depending on how strongly their systems push on each other.
- **Fixing one system alone usually wears off**, because the other stuck systems pull it back.
- A computer search tries combinations of pathways to find ones that move virtual patients back to the healthy valley and keep them there.

## What has it shown so far, and what does that mean?

**It shows that the "stuck switch" idea hangs together.** If the body's systems are linked the way the six ideas suggest, a lasting stuck state is possible, and single fixes would tend to wear off.

**It does not show that PSSD actually works this way.** The numbers inside the model, such as how fast each system recovers and how strongly they affect each other, were chosen by hand. They have not been measured in people or animals. The model gets stuck because it was built to be able to get stuck.

**The "best combination" is not a treatment plan.** Earlier versions of the dashboard showed a combination that helped 100% of virtual patients. When we varied the hand-chosen numbers (December 2026), the same combination worked in only about 72% of stuck virtual patients, and in about 57% when the numbers were varied more widely. Whether virtual patients got stuck at all depended mostly on one overall "how strongly systems feed each other" number, which nobody can measure yet. Details: [docs/sensitivity/sensitivity.md](docs/sensitivity/sensitivity.md).

The pathway names in the model (for example "neurosteroid", "5-HT2C") are **research directions**, not medicines, doses or schedules.

## How to read the dashboard

The [live dashboard](https://r0n1n9.github.io/pssdsim/) has a **Plain English / Scientific** switch at the top.

- **Health score from 0 to 1:** 1.00 is the virtual patient's normal state before the medicine; about 0.30 is the stuck state.
- **"Simulated durable response":** the virtual patient was still at 0.85 or above 90 days after all simulated treatment stopped. This is about virtual patients only.
- **Generations chart:** how the computer search improved over time.
- **Sandbox:** use the controls to see how the model reacts. It is a way to explore the ideas, not a prediction for any real person.

## Why build it at all?

A model like this is useful for three things, none of which require it to be "right" yet:

1. **Finding out which numbers matter most**, so that real studies know what to measure first.
2. **Making predictions that can be checked.** For example, some patients describe short "windows" of feeling better after a fever or anaesthesia. A stuck-switch model predicts that a big jolt can briefly knock the system out of the stuck state; simple permanent damage would not. That can be tested by asking patients.
3. **Helping design real studies**, such as working out which tests would best separate patients into groups and how many patients a study needs.

Next steps are to fit the model to real published numbers and to compare it with simpler explanations. See [RESEARCHERS.md](RESEARCHERS.md).
