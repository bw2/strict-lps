IMAGE_NAME = weisburd/strict-lps:latest

all: build push update_sha

build:
	cd .. && docker build -f docker/Dockerfile -t $(IMAGE_NAME) .

push:
	docker push $(IMAGE_NAME)

# Records the pushed image's digest in sha256.txt and in the list of docker images at the top of ../README.md
update_sha:
	docker pull $(IMAGE_NAME) 2>&1 | grep Digest | cut -c 9- > sha256.txt
	grep -qE '^sha256:[0-9a-f]{64}$$' sha256.txt
	DIGEST=$$(cat sha256.txt) perl -pi -e 's|weisburd/strict-lps\@sha256:[0-9a-f]{64}|weisburd/strict-lps\@$$ENV{DIGEST}|' ../README.md
