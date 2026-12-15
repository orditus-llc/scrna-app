# Updating the deployed scRNA app

The app runs on the server as one Docker container named `scrna-app`, built from the Dockerfile in this repo and served on port **8002**. Users reach it at **https://orditus.ai/scrna/**, which forwards to that port.
An update means: pull the latest `main`, build a new image, and swap the container.

Every image is tagged with the **git commit** it was built from (e.g. `scrna-app:c8d1044`). That way you always know which code is running, you can switch back to any older image still on the server, and you can rebuild any version from git.

Rules:
- Only deploy `main`, and only after the changes are merged and tested locally.
- One person deploys at a time. Tell the team before you start.

---

## One-time setup: CellMarker 2.0 files

CellMarker 2.0 is one of the marker lists behind Cell Type Annotation's marker check. Its website doesn't allow downloads by scripts, and its terms ("free for academic use only") mean the files can't go in the public repository. So they live in a folder on the server, outside the app, and the `docker run` command lends that folder to the app, read-only (the `-v` line). Rebuilds and updates keep the files; this is done once.

1. Get the two files, `Cell_marker_Human.xlsx` and `Cell_marker_Mouse.xlsx`, on any computer: copy them from someone's project folder (`data/markers/cellmarker/`), or download them in a browser from the CellMarker 2.0 website (Download page, "Human cell markers" and "Mouse cell markers"). Use a browser: the website refuses downloads from scripts, so downloading them directly on the server doesn't work.
2. Copy them to the server. On a Mac or Linux computer, from the folder holding the files:

   ```bash
   scp Cell_marker_Human.xlsx Cell_marker_Mouse.xlsx <USER>@<SERVER_IP>:~/
   ```

   On Windows, the same `scp` command works in PowerShell; or use a file-transfer program such as WinSCP or FileZilla (SFTP, same login as `ssh`) and put the files in your home folder on the server.
3. On the server, move them into the shared folder:

   ```bash
   sudo mkdir -p /srv/scrna-data/cellmarker
   sudo mv ~/Cell_marker_Human.xlsx ~/Cell_marker_Mouse.xlsx /srv/scrna-data/cellmarker/
   sudo chmod 755 /srv/scrna-data /srv/scrna-data/cellmarker
   sudo chmod 644 /srv/scrna-data/cellmarker/*.xlsx
   ls -l /srv/scrna-data/cellmarker        # both files, -rw-r--r--
   ```

4. Start (or restart) the container with the `docker run` command in step 5 below.
5. Check: `sudo docker exec scrna-app ls data/markers/cellmarker` lists both files. In the app, run the demo through Cell Type Annotation: the "CellMarker 2.0 isn't installed here" note must not appear.

If the folder is missing or empty, the app still starts and runs; the marker check uses the other marker lists and says CellMarker isn't installed.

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

sudo docker ps --filter name=scrna-app   # the IMAGE column shows which commit is live now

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

sudo docker build -t scrna-app:$TAG .
```

The first build takes a while. Later builds reuse cached layers, so they're faster unless the Python packages or `scripts/` changed.
If the build fails, **stop here**: the old container is still running and nothing has changed for users. Copy the error output and send it over.

> `TAG` only lasts for this terminal session. If you get disconnected, `cd ~/scrna-app` and run the `TAG=...` line again before continuing.

## 5. Replace the running container

```bash
sudo docker rm -f scrna-app

sudo docker run -d --name scrna-app --restart unless-stopped \
  -p 8002:8000 --memory 12g --cpus 4 \
  -v /srv/scrna-data/cellmarker:/srv/scrna/data/markers/cellmarker:ro scrna-app:$TAG
```

Don't change the `--memory` and `--cpus` limits. They stop heavy runs from slowing the other apps on this server.
Keep the `-v` line: it gives the app the CellMarker 2.0 files from the server's own folder (see "One-time setup").

> Anyone using the app at this moment will be disconnected, and anything they uploaded will be lost. Do this when nobody is mid-analysis.

## 6. Check that it worked

```bash
sudo docker ps --filter name=scrna-app   # STATUS "Up ...", IMAGE scrna-app:<new tag>

sudo docker logs --tail 50 scrna-app     # should end with Uvicorn running on http://0.0.0.0:8000
```

Then open **https://orditus.ai/scrna/** in a browser, load a demo dataset, and run a step or two. That is the address users use, so it is the one that has to work.

To watch the logs live (Ctrl+C to stop watching; the app keeps running):

```bash
sudo docker logs -f scrna-app
```

## 7. Rollback: if the new version is broken

List the images on the server, newest first:

```bash
sudo docker images scrna-app
```

Pick the tag that was running before (the one `docker ps` showed in step 2) and start it:

```bash
sudo docker rm -f scrna-app

sudo docker run -d --name scrna-app --restart unless-stopped \
  -p 8002:8000 --memory 12g --cpus 4 \
  -v /srv/scrna-data/cellmarker:/srv/scrna/data/markers/cellmarker:ro scrna-app:<OLD_TAG>
```

Then tell the team what broke (and include `sudo docker logs scrna-app` output from the broken version if you captured it).

## 8. Clean up old images

Keep the **3 most recent** images (the live one plus two to roll back to) and delete the rest:

```bash
sudo docker images scrna-app            # list old images
sudo docker rmi scrna-app:<OLD_TAG>     # remove image. repeat for each old tag
sudo docker image prune -f              # removes untagged leftovers
sudo docker builder prune -f            # clears old build cache
df -h /                            # check the space came back
```

Docker refuses to delete the image the running container uses, so you can't remove the live version by accident.

### Rebuilding an old version that was already deleted

```bash
git checkout <OLD_TAG>
sudo docker build -t scrna-app:<OLD_TAG> .
git checkout main
```

The rebuilt image may differ slightly from the original. A few Python packages in the Dockerfile aren't pinned to exact versions, and the demo data and models are downloaded fresh during the build. The rebuild will be close but maybe not identical, which is why we keep the last few images on disk.

---

## Common problems

| Symptom | Likely cause / fix |
| --- | --- |
| `port is already allocated` | The old container is still running. Run `sudo docker rm -f scrna-app` again |
| `git pull` asks for a password | The repo is public, so pulling needs no login. Check the remote with `git remote -v`: it should be `https://github.com/orditus-llc/scrna-app` |
| https://orditus.ai/scrna/ is down but the container is "Up" | Open `http://<SERVER_IP>:8002`. If that works, the app is fine and the problem is in the forwarding from orditus.ai. Ask whoever manages that domain |
| `no space left on device` | Do the cleanup in step 8 |
| Container keeps restarting | Run `sudo docker logs scrna-app` to see the Python error, then roll back (step 7) |
| Build fails during `download_*.py` | A download site was down. Wait a few minutes, then run `sudo docker build` again |
| Cell Type Annotation says "CellMarker 2.0 isn't installed here" | The `-v` line was left out of `docker run`, or the files aren't in `/srv/scrna-data/cellmarker/`. See "One-time setup" |
| App slow or crashing on big uploads | Run `sudo docker stats scrna-app` to check memory use. Large uploads can hit the 12 GB cap |

## Quick version

```bash
ssh <USER>@<SERVER_IP>

cd ~/scrna-app && git checkout main && git pull origin main

TAG=$(git rev-parse --short HEAD)

sudo docker build -t scrna-app:$TAG . && sudo docker rm -f scrna-app && \
sudo docker run -d --name scrna-app --restart unless-stopped \
  -p 8002:8000 --memory 12g --cpus 4 \
  -v /srv/scrna-data/cellmarker:/srv/scrna/data/markers/cellmarker:ro scrna-app:$TAG   # these 4 lines are one command

sudo docker logs --tail 20 scrna-app

sudo docker images scrna-app                                           # delete all but the newest 3
```
