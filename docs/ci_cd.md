---
title: Continuous Integration and Deployment
layout: docs
---

# Continuous Integration in github
In the spirit of NERS 570, testing is automated as much as possible via github workflows for this code base.
The developers aimed to set up a CI workflow that would check various aspects of the code:

1. **Linting and Formatting**: Is the code written follow the appropriate syntax for Rust? Are there any potential deprecation issues, performance issues, etc.?
2. **Build**: Does the code build appropriately given the dependencies and compilation instructions?
3. **Coverage**: What parts of the code executed? Which lines ran? Which functions were called?
4. **Tests**: Did all written unit tests in the source code run and pass? Which one(s) failed?
5. **Deploy Docs**: Are any new documentation additions compatible with installed software for use by the site engine?

## Best Practices
To ensure code that is recorded on the remote repository maintains functionality, users who incorporate a new feature implementation or alter the code in any way are encouraged to run the tests that the workflow runs *locally*, before pushing code.

Run the following checks prior to pushing code:

```
cargo fmt --all
cargo clippy--workspace --all-targets --all-features -- -D warnings
cargo test --workspace --all-features
env RUSTDOCFLAGS="-D warnings"
cargo doc --workspce --no-deps
```

**What does clippy and the reviews enforce?**

1. Every public item requires an in-line documenation comment ($\texttt{///}$ in Rust)
2. Everyfile requires a $\texttt{//!}$ line describing the file
3. Any type names mentioned in documentation comments should be surrounded by backticks (e.g. `` `ParticleSet` ``)

