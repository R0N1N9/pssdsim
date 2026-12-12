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
- **Most virtual people cannot get stuck at all.** They have no second valley, so no drug can strand them. A small, highly susceptible group can tip.
- **Dose and time matter.** A stronger or longer push tips more of that group.
- **Fixing one system alone usually wears off**, because the other stuck systems pull it back.

## What has it shown so far, and what does that mean?

**It shows that the "stuck switch" idea hangs together.** If the body's systems are linked the way the six ideas suggest, a lasting stuck state is possible, and single fixes would tend to wear off.

**It does not show that PSSD actually works this way.** The numbers inside the model, such as how fast each system recovers and how strongly they affect each other, were chosen by hand. They have not been measured in people or animals. The model gets stuck because it was built to be able to get stuck.

**It currently fails its one outside test.** The FDA collects reports of side effects. We kept those reports out of the model and then compared: the drugs the model calls riskier are not the ones reported more often for genital numbness. Until that changes, treat the model as an illustration of an idea.

**There is no "best combination".** An early version of the dashboard showed one combination helping 100% of virtual patients. That number came from one hand-picked set of settings. The page now tries every combination across 100 altered versions of the model and reports how often each works: about 2 in 10 cases for the best single system, about 9 in 10 for the best three.

The pathway names in the model (for example "neurosteroid", "5-HT2C") are **research directions**, not medicines, doses or schedules.

## How to read the pages

The [model page](https://r0n1n9.github.io/pssdsim/) has four parts:

- **The marble.** Pick a drug, how long it is taken, the dose and how susceptible the person is, and watch whether the marble rolls home. "Overall health" runs from 0 to 100%; 100% is the person's normal state.
- **How common.** The same choice applied to 1,000 virtual people. One number is fitted to a published estimate (about 1 in 216 after an SSRI); the true rate is unknown, so read these as relative.
- **Reality check.** The model's drug ranking next to real-world report data.
- **Getting unstuck.** Tick systems to push back on. "Stayed well after stopping" means still at 85% health or above three months after a four-month treatment ends. This is about virtual patients only.

The [evidence page](https://r0n1n9.github.io/pssdsim/workbench.html) is separate from the simulation. It lists the published papers behind each idea, compounds researchers have linked to it, and the experiment still missing. Every paper and quote is checked automatically. No compound listed there has been tested in a PSSD trial.

## Why build it at all?

A model like this is useful for three things, none of which require it to be "right" yet:

1. **Finding out which numbers matter most**, so that real studies know what to measure first.
2. **Making predictions that can be checked.** For example, some patients describe short "windows" of feeling better after a fever or anaesthesia. A stuck-switch model predicts that a big jolt can briefly knock the system out of the stuck state; simple permanent damage would not. That can be tested by asking patients.
3. **Helping design real studies**, such as working out which tests would best separate patients into groups and how many patients a study needs.

Next steps are to fit the model to real published numbers and to compare it with simpler explanations. See [RESEARCHERS.md](RESEARCHERS.md).
