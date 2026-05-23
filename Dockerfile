# set base image (host OS)
FROM ubuntu:22.04

# install dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
                build-essential \
                wget \
                unzip \
                vim \
                python3.11 \
                python3-pip \
                python3-setuptools \
                python3-dev \
                plink1.9
#TODO CHANGE OUTDATED LINK 
# install plink2 (29 of august 2023 version)
RUN wget https://s3.amazonaws.com/plink2-assets/alpha4/plink2_linux_x86_64_20230829.zip && \
    unzip plink2_linux_x86_64_20230829.zip -d /usr/bin


# install gcta-1.94.1
RUN wget https://yanglab.westlake.edu.cn/software/gcta/bin/gcta-1.94.1-linux-kernel-3-x86_64.zip && \
    unzip gcta-1.94.1-linux-kernel-3-x86_64.zip -d /usr/bin

# wget https://fsl.fmrib.ox.ac.uk/fsldownloads/fslconda/releases/fslinstaller.py
# python fslinstaller.py

RUN \
   echo 'alias python="/usr/bin/python3"' >> /root/.bashrc && \
   echo 'alias python="/usr/bin/python2"' >> /root/.bashrc && \
   echo 'alias pip="/usr/bin/pip3"' >> /root/.bashrc && \
   . /root/.bashrc

# copy the dependencies file to the working directory
COPY requirements.txt .
RUN pip install -r requirements.txt

COPY . /app/code
WORKDIR /app/code
# RUN rm config_paths.ini && mv config_paths_tgcc.ini config_paths.ini

ENV SOFTWARES_PATH=/usr/bin
ENV PATH=${SOFTWARES_PATH}:$PATH
