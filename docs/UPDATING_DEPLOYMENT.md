# Updating the deployed scRNA app

The app runs on the server as one Docker container named `scrna-app`, built from the Dockerfile in this repo and served on port **8002**. Users reach it at **https://orditus.ai/scrna/**, which forwards to that port.
An update means: pull the latest `main`, build a new image, and swap the container.

Every image is tagged with the **git commit** it was built from (e.g. `scrna-app:c8d1044`). That way you always know which code is running, you can switch back to any older image still on the server, and you can rebuild any version from git.

Rules:
- Only deploy `main`, and only after the changes are merged and tested locally.
- One person deploys at a time. Tell the team before you start.

---

## 1. Log in to the server

Run these commands (Mac -- use Terminal app):

```bash
ssh <USER>@<SERVER_IP>     # example: 'ssh orditus@123.456.78.90'

cd ~/scrna-app
```

## 2. Check the current state

```bash
git status                 # should say "working tree clean"

git branch --show-current  # should be main

docker ps --filter name=scrna-app   # the IMAGE column shows which commit is live now

df -h /                    # free disk space: each image is several GB
```

If `git status` shows local changes, **stop and ask** before going further. Don't discard them.
**If free disk space is under ~20 GB**, do the cleanup in step 8 first.

## 3. Pull the new code

```bash
git checkout main

git pull origin main

git log --oneline -5       # confirm the commits you expect are there
```

## 4. Build the new image, tagged with the commit

```bash
TAG=$(git rev-parse --short HEAD)  # set variable 'TAG' to be most current commit

echo $TAG                          # confirm it matches the beginning of the commit ID

docker build -t scrna-app:$TAG .
```

The first build takes a while. Later builds reuse cached layers, so they're faster unless the Python packages or `scripts/` changed.
If the build fails, **stop here**: the old container is still running and nothing has changed for users. Copy the error output and send it over.

> `TAG` only lasts for this terminal session. If you get disconnected, `cd ~/scrna-app` and run the `TAG=...` line again before continuing.

## 5. Replace the running container

```bash
docker rm -f scrna-app

docker run -d --name scrna-app --restart unless-stopped \
  -p 8002:8000 --memory 12g --cpus 4 scrna-app:$TAG
```

Don't change the `--memory` and `--cpus` limits. They stop heavy runs from slowing the other apps on this server.

> Anyone using the app at this moment will be disconnected, and anything they uploaded will be lost. Do this when nobody is mid-analysis.

## 6. Check that it worked

```bash
docker ps --filter name=scrna-app   # STATUS "Up ...", IMAGE scrna-app:<new tag>

docker logs --tail 50 scrna-app     # should end with Uvicorn running on http://0.0.0.0:8000
```

Then open **https://orditus.ai/scrna/** in a browser, load a demo dataset, and run a step or two. That is the address users use, so it is the one that has to work.

To watch the logs live (Ctrl+C to stop watching; the app keeps running):

```bash
docker logs -f scrna-app
```

## 7. Rollback: if the new version is broken

List the images on the server, newest first:

```bash
docker images scrna-app
```

Pick the tag that was running before (the one `docker ps` showed in step 2) and start it:

```bash
docker rm -f scrna-app

docker run -d --name scrna-app --restart unless-stopped \
  -p 8002:8000 --memory 12g --cpus 4 scrna-app:<OLD_TAG>
```

Then tell the team what broke (and include `docker logs scrna-app` output from the broken version if you captured it).

## 8. Clean up old images

Keep the **3 most recent** images (the live one plus two to roll back to) and delete the rest:

```bash
docker images scrna-app            # list old images
docker rmi scrna-app:<OLD_TAG>     # remove image. repeat for each old tag
docker image prune -f              # removes untagged leftovers
docker builder prune -f            # clears old build cache
df -h /                            # check the space came back
```

Docker refuses to delete the image the running container uses, so you can't remove the live version by accident.

### Rebuilding an old version that was already deleted

```bash
git checkout <OLD_TAG>
docker build -t scrna-app:<OLD_TAG> .
git checkout main
```

The rebuilt image may differ slightly from the original. A few Python packages in the Dockerfile aren't pinned to exact versions, and the demo data and models are downloaded fresh during the build. The rebuild will be close but maybe not identical, which is why we keep the last few images on disk.

---

## Common problems

| Symptom | Likely cause / fix |
| --- | --- |
| `permission denied` on docker commands | Your user isn't in the `docker` group. Prefix the commands with `sudo`, or ask to be added to the group |
| `port is already allocated` | The old container is still running. Run `docker rm -f scrna-app` again |
| `git pull` asks for a password | The repo is public, so pulling needs no login. Check the remote with `git remote -v`: it should be `https://github.com/orditus-llc/scrna-app` |
| https://orditus.ai/scrna/ is down but the container is "Up" | Open `http://<SERVER_IP>:8002`. If that works, the app is fine and the problem is in the forwarding from orditus.ai. Ask whoever manages that domain |
| `no space left on device` | Do the cleanup in step 8 |
| Container keeps restarting | Run `docker logs scrna-app` to see the Python error, then roll back (step 7) |
| Build fails during `download_*.py` | A download site was down. Wait a few minutes, then run `docker build` again |
| App slow or crashing on big uploads | Run `docker stats scrna-app` to check memory use. Large uploads can hit the 12 GB cap |

## Quick version

```bash
ssh <USER>@<SERVER_IP>

cd ~/scrna-app && git checkout main && git pull origin main

TAG=$(git rev-parse --short HEAD)

docker build -t scrna-app:$TAG . && docker rm -f scrna-app && \
docker run -d --name scrna-app --restart unless-stopped \
  -p 8002:8000 --memory 12g --cpus 4 scrna-app:$TAG               # these 3 lines are one command

docker logs --tail 20 scrna-app

docker images scrna-app                                           # delete all but the newest 3
```
