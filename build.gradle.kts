plugins {
    `java-library`
    `maven-publish`
}

group = "org.fossify"
version = providers.environmentVariable("VERSION").getOrElse("local")

java {
    withSourcesJar()
}

tasks.withType<JavaCompile>().configureEach {
    options.release = 17
}

publishing {
    publications {
        create<MavenPublication>("exactmath") {
            from(components["java"])
        }
    }
}
