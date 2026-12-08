# Shiny parameter-exploration app. The versioned rocker/shiny tag also pins the R version and
# the CRAN snapshot (Posit Package Manager date) that install.packages() uses, so builds are reproducible.
FROM rocker/shiny:4.3.2
LABEL authors="Marcin Kierczak"

RUN apt-get update && \
    apt-get install -y --no-install-recommends libxml2-dev libudunits2-dev && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists/*

RUN Rscript -e 'install.packages(c("shiny","bslib","ggplot2","kableExtra","jsonlite"))'

# Build from the checked-out source (i.e. the tagged commit), not from a fresh git clone.
COPY shiny/ /srv/shiny-server/app/
RUN chown -R shiny:shiny /srv/shiny-server/app

EXPOSE 8787

CMD ["R", "-e", "shiny::runApp('/srv/shiny-server/app/', host = '0.0.0.0', port = 8787)"]

# docker build -t nbisweden/phemulator:latest .
# docker run --rm -p 8787:8787 nbisweden/phemulator:latest
