IMAGE_NAME = expansion-hunter:latest
PREFIX = docker.io/weisburd

.PHONY: all build push update_sha

all: build push update_sha

# EH_GIT_COMMIT_SHA becomes the Commit written in the output's RunInfo; with EH_GIT_COMMIT_DATE it is shown in the
# startup line. Needs BuildKit (the default since Docker 23).
build:
	cd .. && docker build -f docker/Dockerfile --build-arg EH_GIT_COMMIT_SHA=$$(git rev-parse --short HEAD) --build-arg EH_GIT_COMMIT_DATE=$$(git log -1 --format=%cs) -t $(PREFIX)/$(IMAGE_NAME) .

push:
	docker push $(PREFIX)/$(IMAGE_NAME)

update_sha:
	docker pull $(PREFIX)/$(IMAGE_NAME) 2>&1 | grep Digest | cut -c 9- > sha256.txt
	grep -qE '^sha256:[0-9a-f]{64}$$' sha256.txt
	DIGEST=$$(cat sha256.txt) perl -pi -e 's|weisburd/expansion-hunter\@sha256:[0-9a-f]{64}|weisburd/expansion-hunter\@$$ENV{DIGEST}|' ../README.md
