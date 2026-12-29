---
title: Guard against publishing the source
---
This repository is built and published by .github/workflows/deploy.yml.

The repository's Pages setting is still "Deploy from a branch". With that setting GitHub also publishes the unbuilt
source after every push, and visitors get an empty page until the real build is ready. The unknown tag below makes that
second build stop with an error, so the last good version of the site stays online.

A failed "pages build and deployment" run is therefore expected. To retire this file, a repository owner sets
Settings > Pages > Source to "GitHub Actions" and then deletes it.

{% stop_branch_build %}
